#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cerrno>
#include <charconv>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <queue>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

// The benchmark guarantees gzip inputs but its minimal compiler image need not
// install zlib's header. These are the stable gzFile ABI declarations we use.
extern "C" {
    using gzFile = void *;
    gzFile gzopen(const char *, const char *);
    int gzbuffer(gzFile, unsigned);
    char *gzgets(gzFile, char *, int);
    int gzeof(gzFile);
    int gzclose(gzFile);
}
constexpr int Z_OK = 0;

namespace fs = std::filesystem;

namespace {

constexpr unsigned K = 31;
constexpr uint64_t KMER_MASK = (uint64_t{1} << (2 * K)) - 1;
constexpr uint64_t KEY_MASK = KMER_MASK;
constexpr uint64_t READY = uint64_t{1} << 62;
constexpr uint64_t BUSY = uint64_t{1} << 63;
constexpr unsigned SOLID_MINIMUM = 2;
constexpr size_t MIN_CONTIG = 500;

[[noreturn]] void fail(const std::string &message) {
    std::cerr << "community_assembler: " << message << '\n';
    std::exit(1);
}

uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

uint64_t reverse_complement(uint64_t x) {
    // Complement, reverse 32 two-bit groups with a SWAR permutation, then
    // discard the unused group (K is 31). This is also used by graph lookups.
    x ^= KMER_MASK;
    x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
    x = ((x & 0x0f0f0f0f0f0f0f0fULL) << 4) | ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL);
    x = ((x & 0x00ff00ff00ff00ffULL) << 8) | ((x >> 8) & 0x00ff00ff00ff00ffULL);
    x = ((x & 0x0000ffff0000ffffULL) << 16) | ((x >> 16) & 0x0000ffff0000ffffULL);
    x = (x << 32) | (x >> 32);
    return x >> 2;
}

uint64_t canonical(uint64_t x) {
    const uint64_t r = reverse_complement(x);
    return std::min(x, r);
}

int base_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

class Bloom {
public:
    explicit Bloom(size_t bytes) {
        size_t words = std::max<size_t>(1024, bytes / sizeof(uint64_t));
        words = std::bit_floor(words);
        words_ = words;
        bits_ = words_ * 64;
        data_.reset(static_cast<uint64_t *>(std::calloc(words_, sizeof(uint64_t))));
        if (!data_) fail("cannot allocate Bloom filter");
    }

    bool contains(uint64_t key) const {
        const uint64_t a = mix64(key);
        const uint64_t b = std::rotl(mix64(key ^ 0xd6e8feb86659fd93ULL), 17) | 1ULL;
        for (unsigned i = 0; i < 3; ++i) {
            const uint64_t bit = (a + i * b) & (bits_ - 1);
            const uint64_t word = std::atomic_ref<uint64_t>(data_.get()[bit >> 6]).load(
                std::memory_order_relaxed);
            if (!(word & (uint64_t{1} << (bit & 63)))) return false;
        }
        return true;
    }

    // Set the three first-seen bits and independently promote each bit that
    // was already occupied. Unlike an all-or-nothing test, two simultaneous
    // observations cannot each win a different bit and lose a true count-two
    // k-mer: between them, every destination bit is promoted.
    void observe_and_promote(uint64_t key, Bloom &destination) {
        const uint64_t a = mix64(key);
        const uint64_t b = std::rotl(mix64(key ^ 0xd6e8feb86659fd93ULL), 17) | 1ULL;
        const uint64_t da = mix64(key);
        const uint64_t db = std::rotl(mix64(key ^ 0xd6e8feb86659fd93ULL), 17) | 1ULL;
        for (unsigned i = 0; i < 3; ++i) {
            const uint64_t bit = (a + i * b) & (bits_ - 1);
            const uint64_t mask = uint64_t{1} << (bit & 63);
            const uint64_t old = std::atomic_ref<uint64_t>(data_[bit >> 6]).fetch_or(
                mask, std::memory_order_relaxed);
            if (old & mask) {
                const uint64_t dest_bit = (da + i * db) & (destination.bits_ - 1);
                std::atomic_ref<uint64_t>(destination.data_[dest_bit >> 6]).fetch_or(
                    uint64_t{1} << (dest_bit & 63), std::memory_order_relaxed);
            }
        }
    }

    double estimated_items() const {
        uint64_t occupied = 0;
        for (size_t i = 0; i < words_; ++i) occupied += std::popcount(data_[i]);
        const double fraction = std::min(0.999999999,
            static_cast<double>(occupied) / static_cast<double>(bits_));
        return -std::log1p(-fraction) * static_cast<double>(bits_) / 3.0;
    }

    size_t bytes() const { return words_ * sizeof(uint64_t); }

private:
    struct FreeDeleter { void operator()(uint64_t *p) const { std::free(p); } };
    std::unique_ptr<uint64_t[], FreeDeleter> data_;
    size_t words_ = 0;
    uint64_t bits_ = 0;
};

class KmerTable {
public:
    explicit KmerTable(size_t capacity) {
        capacity_ = std::bit_ceil(std::max<size_t>(capacity, 1024));
        mask_ = capacity_ - 1;
        keys_.reset(static_cast<uint64_t *>(std::calloc(capacity_, sizeof(uint64_t))));
        counts_.reset(static_cast<uint8_t *>(std::calloc(capacity_, sizeof(uint8_t))));
        if (!keys_ || !counts_) fail("cannot allocate exact k-mer table");
    }

    void increment(uint64_t key) {
        const uint64_t ready = READY | key;
        const uint64_t busy = BUSY | key;
        size_t pos = mix64(key) & mask_;
        for (size_t probes = 0; probes < capacity_; ++probes, pos = (pos + 1) & mask_) {
            auto cell = std::atomic_ref<uint64_t>(keys_[pos]);
            uint64_t observed = cell.load(std::memory_order_acquire);
            if (observed == ready) {
                increment_count(pos);
                return;
            }
            if (observed == busy) {
                do { observed = cell.load(std::memory_order_acquire); } while (observed == busy);
                if (observed == ready) {
                    increment_count(pos);
                    return;
                }
            }
            if (observed == 0) {
                uint64_t expected = 0;
                if (cell.compare_exchange_strong(expected, busy, std::memory_order_acq_rel)) {
                    counts_[pos] = 1;
                    cell.store(ready, std::memory_order_release);
                    const size_t n = filled_.fetch_add(1, std::memory_order_relaxed) + 1;
                    if (n * 10 > capacity_ * 8) fail("k-mer table estimate was too small");
                    return;
                }
                // A competing worker may just have claimed this exact key.
                // Finish at that slot instead of probing onward and creating a
                // duplicate whose split counts could fall below solidity.
                if (expected == busy) {
                    do { expected = cell.load(std::memory_order_acquire); } while (expected == busy);
                }
                if (expected == ready) {
                    increment_count(pos);
                    return;
                }
                continue;
            }
        }
        fail("k-mer table is full");
    }

    bool find(uint64_t key, size_t &slot, uint8_t &count) const {
        const uint64_t ready = READY | key;
        size_t pos = mix64(key) & mask_;
        for (size_t probes = 0; probes < capacity_; ++probes, pos = (pos + 1) & mask_) {
            const uint64_t observed = keys_[pos];
            if (observed == 0) return false;
            if (observed == ready) {
                slot = pos;
                count = counts_[pos];
                return true;
            }
        }
        return false;
    }

    bool active(uint64_t oriented, size_t *slot_out = nullptr, uint8_t *count_out = nullptr) const {
        size_t slot;
        uint8_t count;
        if (!find(canonical(oriented), slot, count) || count < SOLID_MINIMUM) return false;
        if (slot_out) *slot_out = slot;
        if (count_out) *count_out = count;
        return true;
    }

    uint64_t key_at(size_t slot) const { return keys_[slot] & KEY_MASK; }
    uint8_t count_at(size_t slot) const { return counts_[slot]; }
    bool occupied(size_t slot) const { return (keys_[slot] & READY) != 0; }
    void deactivate(size_t slot) { counts_[slot] = 0; }
    size_t capacity() const { return capacity_; }
    size_t filled() const { return filled_.load(); }
    std::array<uint64_t, 16> histogram() const {
        std::array<uint64_t, 16> h{};
        for (size_t i = 0; i < capacity_; ++i) {
            if (occupied(i)) ++h[std::min<unsigned>(counts_[i], h.size() - 1)];
        }
        return h;
    }

private:
    void increment_count(size_t pos) {
        auto cell = std::atomic_ref<uint8_t>(counts_[pos]);
        uint8_t old = cell.load(std::memory_order_relaxed);
        while (old != 255 && !cell.compare_exchange_weak(old, static_cast<uint8_t>(old + 1),
               std::memory_order_relaxed)) {}
    }

    struct Free64 { void operator()(uint64_t *p) const { std::free(p); } };
    struct Free8 { void operator()(uint8_t *p) const { std::free(p); } };
    std::unique_ptr<uint64_t[], Free64> keys_;
    std::unique_ptr<uint8_t[], Free8> counts_;
    size_t capacity_ = 0, mask_ = 0;
    std::atomic<size_t> filled_{0};
};

struct Batch {
    std::vector<std::string> sequences;
    std::vector<std::string> qualities;
};

class BatchQueue {
public:
    void push(Batch &&batch) {
        std::unique_lock lock(mu_);
        room_.wait(lock, [&] { return queue_.size() < 24; });
        queue_.push(std::move(batch));
        ready_.notify_one();
    }
    bool pop(Batch &batch) {
        std::unique_lock lock(mu_);
        ready_.wait(lock, [&] { return !queue_.empty() || producers_ == 0; });
        if (queue_.empty()) return false;
        batch = std::move(queue_.front());
        queue_.pop();
        room_.notify_one();
        return true;
    }
    void add_producer() {
        std::lock_guard lock(mu_);
        ++producers_;
    }
    void producer_done() {
        std::lock_guard lock(mu_);
        if (--producers_ == 0) ready_.notify_all();
    }
private:
    std::mutex mu_;
    std::condition_variable ready_, room_;
    std::queue<Batch> queue_;
    size_t producers_ = 0;
};

bool gz_readline(gzFile file, std::string &line) {
    line.clear();
    std::array<char, 65536> buffer{};
    while (true) {
        char *result = gzgets(file, buffer.data(), static_cast<int>(buffer.size()));
        if (!result) return !line.empty();
        const size_t n = std::strlen(buffer.data());
        line.append(buffer.data(), n);
        if (n && buffer[n - 1] == '\n') break;
        if (gzeof(file)) break;
    }
    while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
    return true;
}

void read_fastq(const fs::path &path, BatchQueue &queue) {
    gzFile file = gzopen(path.c_str(), "rb");
    if (!file) fail("cannot open input " + path.string());
    gzbuffer(file, 1 << 20);
    std::string header, sequence, plus, quality;
    Batch batch;
    batch.sequences.reserve(4096);
    batch.qualities.reserve(4096);
    while (gz_readline(file, header)) {
        if (!gz_readline(file, sequence) || !gz_readline(file, plus) || !gz_readline(file, quality))
            fail("truncated FASTQ file " + path.string());
        if (sequence.size() != quality.size()) fail("sequence/quality length mismatch in " + path.string());
        batch.sequences.push_back(std::move(sequence));
        batch.qualities.push_back(std::move(quality));
        if (batch.sequences.size() == 4096) {
            queue.push(std::move(batch));
            batch = Batch{};
            batch.sequences.reserve(4096);
            batch.qualities.reserve(4096);
        }
    }
    if (!batch.sequences.empty()) queue.push(std::move(batch));
    if (gzclose(file) != Z_OK) fail("error while reading " + path.string());
    queue.producer_done();
}

template<class Function>
void for_each_kmer(const std::string &sequence, const std::string &quality, Function &&function) {
    uint64_t rolling = 0;
    uint64_t reverse = 0;
    unsigned valid = 0;
    for (size_t i = 0; i < sequence.size(); ++i) {
        const int b = base_code(sequence[i]);
        // Q10 removes the noisiest tail bases without sacrificing useful low-abundance reads.
        if (b < 0 || static_cast<unsigned char>(quality[i]) < static_cast<unsigned char>('+' /* Q10 */)) {
            rolling = 0;
            reverse = 0;
            valid = 0;
            continue;
        }
        rolling = ((rolling << 2) | static_cast<unsigned>(b)) & KMER_MASK;
        reverse = (reverse >> 2) | (static_cast<uint64_t>(b ^ 3) << (2 * (K - 1)));
        if (++valid >= K) function(std::min(rolling, reverse));
    }
}

template<class Processor>
uint64_t process_fastqs(const std::vector<fs::path> &paths, unsigned threads, Processor processor) {
    BatchQueue queue;
    for (size_t i = 0; i < paths.size(); ++i) queue.add_producer();
    std::vector<std::thread> readers;
    readers.reserve(paths.size());
    for (const auto &path : paths) readers.emplace_back(read_fastq, path, std::ref(queue));

    const unsigned workers = std::max(1u, threads > paths.size() ? threads - static_cast<unsigned>(paths.size()) : 1u);
    std::atomic<uint64_t> bases{0};
    std::vector<std::thread> pool;
    pool.reserve(workers);
    for (unsigned t = 0; t < workers; ++t) {
        pool.emplace_back([&] {
            Batch batch;
            uint64_t local_bases = 0;
            while (queue.pop(batch)) {
                for (size_t i = 0; i < batch.sequences.size(); ++i) {
                    local_bases += batch.sequences[i].size();
                    processor(batch.sequences[i], batch.qualities[i]);
                }
                batch = Batch{};
            }
            bases.fetch_add(local_bases, std::memory_order_relaxed);
        });
    }
    for (auto &reader : readers) reader.join();
    for (auto &worker : pool) worker.join();
    return bases.load();
}

std::vector<fs::path> read_manifest(const fs::path &manifest) {
    std::ifstream input(manifest);
    if (!input) fail("cannot open manifest " + manifest.string());
    std::string line;
    if (!std::getline(input, line))
        fail("empty manifest");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line != "sample\ttech\tfiles")
        fail("manifest must begin with sample<TAB>tech<TAB>files");
    std::vector<fs::path> paths;
    const fs::path base = fs::absolute(manifest).parent_path();
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        const size_t a = line.find('\t');
        const size_t b = a == std::string::npos ? a : line.find('\t', a + 1);
        if (a == std::string::npos || b == std::string::npos) fail("malformed manifest row");
        const std::string tech = line.substr(a + 1, b - a - 1);
        if (tech != "illumina") fail("this build enters only the short (illumina) track");
        std::string files = line.substr(b + 1);
        size_t start = 0;
        while (start <= files.size()) {
            const size_t comma = files.find(',', start);
            const std::string name = files.substr(start, comma == std::string::npos ? comma : comma - start);
            if (name.empty()) fail("empty FASTQ path in manifest");
            fs::path path(name);
            if (path.is_relative()) path = base / path;
            if (!fs::is_regular_file(path)) fail("input does not exist: " + path.string());
            paths.push_back(path);
            if (comma == std::string::npos) break;
            start = comma + 1;
        }
    }
    if (paths.empty()) fail("manifest has no input files");
    return paths;
}

struct Extensions {
    unsigned degree = 0;
    uint64_t sole = 0;
    size_t sole_slot = 0;
};

struct Candidate {
    uint64_t key = 0;
    size_t slot = 0;
    uint8_t count = 0;
};

struct Candidates {
    std::array<Candidate, 4> items{};
    unsigned size = 0;
    uint8_t maximum = 0;
};

Candidates raw_successors(const KmerTable &table, uint64_t oriented) {
    Candidates result;
    for (uint64_t b = 0; b < 4; ++b) {
        const uint64_t next = ((oriented << 2) & KMER_MASK) | b;
        size_t slot;
        uint8_t count;
        if (table.active(next, &slot, &count)) {
            result.items[result.size++] = Candidate{next, slot, count};
            result.maximum = std::max(result.maximum, count);
        }
    }
    return result;
}

Candidates raw_predecessors(const KmerTable &table, uint64_t oriented) {
    Candidates result;
    constexpr unsigned shift = 2 * (K - 1);
    for (uint64_t b = 0; b < 4; ++b) {
        const uint64_t previous = (oriented >> 2) | (b << shift);
        size_t slot;
        uint8_t count;
        if (table.active(previous, &slot, &count)) {
            result.items[result.size++] = Candidate{previous, slot, count};
            result.maximum = std::max(result.maximum, count);
        }
    }
    return result;
}

Extensions successors(const KmerTable &table, uint64_t oriented) {
    Extensions result;
    uint8_t from_count = 0;
    if (!table.active(oriented, nullptr, &from_count)) return result;
    const Candidates choices = raw_successors(table, oriented);
    for (unsigned i = 0; i < choices.size; ++i) {
        const Candidate &next = choices.items[i];
        const auto supported = [](uint8_t count, uint8_t maximum) {
            if (count <= 2) return count == maximum;
            if (count == 3) return static_cast<unsigned>(count) * 2 >= maximum;
            return true;
        };
        const Candidates inputs = raw_predecessors(table, next.key);
        if (!supported(next.count, choices.maximum) || !supported(from_count, inputs.maximum)) continue;
        ++result.degree;
        result.sole = next.key;
        result.sole_slot = next.slot;
    }
    return result;
}

Extensions predecessors(const KmerTable &table, uint64_t oriented) {
    Extensions result;
    uint8_t to_count = 0;
    if (!table.active(oriented, nullptr, &to_count)) return result;
    const Candidates choices = raw_predecessors(table, oriented);
    for (unsigned i = 0; i < choices.size; ++i) {
        const Candidate &previous = choices.items[i];
        const auto supported = [](uint8_t count, uint8_t maximum) {
            if (count <= 2) return count == maximum;
            if (count == 3) return static_cast<unsigned>(count) * 2 >= maximum;
            return true;
        };
        const Candidates outputs = raw_successors(table, previous.key);
        if (!supported(previous.count, choices.maximum) || !supported(to_count, outputs.maximum)) continue;
        ++result.degree;
        result.sole = previous.key;
        result.sole_slot = previous.slot;
    }
    return result;
}

struct ShortPath {
    std::vector<size_t> slots;
    uint64_t endpoint = 0;
    bool ended = false;
    bool tip = false;
    double mean_count = 0;
};

ShortPath trace_short_path(const KmerTable &table, const Candidate &first) {
    ShortPath path;
    path.slots.reserve(K + 3);
    uint64_t current = first.key;
    uint64_t count_sum = 0;
    Candidate edge = first;
    for (unsigned length = 0; length <= K + 1; ++length) {
        path.slots.push_back(edge.slot);
        count_sum += edge.count;
        const Candidates after = raw_successors(table, current);
        if (after.size == 0) {
            path.ended = true;
            path.tip = true;
            break;
        }
        if (after.size != 1) break;
        const Candidate next = after.items[0];
        const Candidates into_next = raw_predecessors(table, next.key);
        if (into_next.size != 1) {
            path.ended = true;
            path.endpoint = next.key;
            break;
        }
        current = next.key;
        edge = next;
    }
    path.mean_count = static_cast<double>(count_sum) / std::max<size_t>(1, path.slots.size());
    return path;
}

uint64_t clean_short_errors(KmerTable &table, unsigned threads) {
    std::atomic<size_t> next_block{0};
    constexpr size_t block_size = 32768;
    std::vector<std::vector<size_t>> removals(threads);
    auto worker = [&](unsigned id) {
        auto &remove = removals[id];
        while (true) {
            const size_t begin = next_block.fetch_add(block_size);
            if (begin >= table.capacity()) break;
            const size_t end = std::min(table.capacity(), begin + block_size);
            for (size_t slot = begin; slot < end; ++slot) {
                if (!table.occupied(slot) || table.count_at(slot) < SOLID_MINIMUM) continue;
                // Test both DNA orientations; a tip or bubble can open on either side.
                const uint64_t key = table.key_at(slot);
                for (uint64_t oriented : {key, reverse_complement(key)}) {
                    const Candidates branches = raw_successors(table, oriented);
                    if (branches.size < 2) continue;
                    std::array<ShortPath, 4> paths;
                    for (unsigned i = 0; i < branches.size; ++i)
                        paths[i] = trace_short_path(table, branches.items[i]);
                    for (unsigned i = 0; i < branches.size; ++i) {
                        if (!paths[i].ended || paths[i].mean_count > 3.05) continue;
                        double strongest = paths[i].mean_count;
                        for (unsigned j = 0; j < branches.size; ++j) {
                            if (j == i || !paths[j].ended) continue;
                            const bool comparable = paths[i].tip ||
                                (!paths[j].tip && paths[j].endpoint == paths[i].endpoint);
                            if (comparable) strongest = std::max(strongest, paths[j].mean_count);
                        }
                        if (strongest >= paths[i].mean_count * 1.45) {
                            remove.insert(remove.end(), paths[i].slots.begin(), paths[i].slots.end());
                        }
                    }
                }
            }
        }
    };
    std::vector<std::thread> pool;
    for (unsigned i = 0; i < threads; ++i) pool.emplace_back(worker, i);
    for (auto &thread : pool) thread.join();
    uint64_t removed = 0;
    for (auto &part : removals) {
        for (size_t slot : part) {
            if (table.count_at(slot) >= SOLID_MINIMUM) {
                table.deactivate(slot);
                ++removed;
            }
        }
    }
    return removed;
}

bool can_extend_back(const KmerTable &table, uint64_t oriented) {
    const Extensions before = predecessors(table, oriented);
    return before.degree == 1 && successors(table, before.sole).degree == 1;
}

std::string decode(uint64_t oriented) {
    std::string sequence(K, 'A');
    static constexpr char alphabet[] = "ACGT";
    for (size_t i = K; i-- > 0;) {
        sequence[i] = alphabet[oriented & 3];
        oriented >>= 2;
    }
    return sequence;
}

class Visited {
public:
    explicit Visited(size_t slots) : words_((slots + 63) / 64) {
        data_.reset(static_cast<uint64_t *>(std::calloc(words_, sizeof(uint64_t))));
        if (!data_) fail("cannot allocate graph visitation bitmap");
    }
    bool claim(size_t slot) {
        const uint64_t mask = uint64_t{1} << (slot & 63);
        const uint64_t old = std::atomic_ref<uint64_t>(data_[slot >> 6]).fetch_or(mask,
            std::memory_order_relaxed);
        return !(old & mask);
    }
    bool seen(size_t slot) const {
        return (std::atomic_ref<uint64_t>(data_[slot >> 6]).load(std::memory_order_relaxed)
                >> (slot & 63)) & 1;
    }
private:
    struct FreeDeleter { void operator()(uint64_t *p) const { std::free(p); } };
    std::unique_ptr<uint64_t[], FreeDeleter> data_;
    size_t words_;
};

std::string walk_unitig(const KmerTable &table, Visited &visited, uint64_t oriented) {
    std::string sequence = decode(oriented);
    while (true) {
        const Extensions after = successors(table, oriented);
        if (after.degree != 1) break;
        const Extensions before_next = predecessors(table, after.sole);
        if (before_next.degree != 1) break;
        if (!visited.claim(after.sole_slot)) break;
        static constexpr char alphabet[] = "ACGT";
        sequence.push_back(alphabet[after.sole & 3]);
        oriented = after.sole;
    }
    return sequence;
}

std::vector<std::string> compact_graph(const KmerTable &table, unsigned threads) {
    Visited visited(table.capacity());
    std::vector<std::vector<std::string>> local(threads);
    std::atomic<size_t> next_block{0};
    constexpr size_t block_size = 16384;
    auto worker = [&](unsigned id) {
        while (true) {
            const size_t begin = next_block.fetch_add(block_size);
            if (begin >= table.capacity()) break;
            const size_t end = std::min(table.capacity(), begin + block_size);
            for (size_t slot = begin; slot < end; ++slot) {
                if (!table.occupied(slot) || table.count_at(slot) < SOLID_MINIMUM || visited.seen(slot)) continue;
                const uint64_t forward = table.key_at(slot);
                uint64_t start;
                if (!can_extend_back(table, forward)) start = forward;
                else {
                    const uint64_t reverse = reverse_complement(forward);
                    if (can_extend_back(table, reverse)) continue;
                    start = reverse;
                }
                if (!visited.claim(slot)) continue;
                std::string contig = walk_unitig(table, visited, start);
                if (contig.size() >= MIN_CONTIG) local[id].push_back(std::move(contig));
            }
        }
    };
    std::vector<std::thread> pool;
    for (unsigned i = 0; i < threads; ++i) pool.emplace_back(worker, i);
    for (auto &thread : pool) thread.join();

    // Components with no endpoint are isolated cycles; linearize each once.
    for (size_t slot = 0; slot < table.capacity(); ++slot) {
        if (!table.occupied(slot) || table.count_at(slot) < SOLID_MINIMUM || !visited.claim(slot)) continue;
        std::string contig = walk_unitig(table, visited, table.key_at(slot));
        if (contig.size() >= MIN_CONTIG) local[0].push_back(std::move(contig));
    }
    std::vector<std::string> contigs;
    size_t total = 0;
    for (const auto &part : local) total += part.size();
    contigs.reserve(total);
    for (auto &part : local) for (auto &contig : part) contigs.push_back(std::move(contig));
    std::sort(contigs.begin(), contigs.end(), [](const auto &a, const auto &b) { return a.size() > b.size(); });
    return contigs;
}

void write_fasta(const fs::path &path, const std::vector<std::string> &contigs) {
    std::ofstream output(path);
    if (!output) fail("cannot create output " + path.string());
    size_t id = 0;
    uint64_t total = 0;
    for (const auto &sequence : contigs) {
        output << ">conservative_unitig_" << ++id << " length=" << sequence.size() << '\n';
        for (size_t pos = 0; pos < sequence.size(); pos += 100)
            output << sequence.substr(pos, 100) << '\n';
        total += sequence.size();
    }
    output.close();
    if (!output) fail("error writing output " + path.string());
    std::cerr << "wrote " << contigs.size() << " contigs and " << total << " bases\n";
}

} // namespace

int main(int argc, char **argv) {
    if (argc != 4) fail("usage: community_assembler manifest.tsv out.fa threads");
    unsigned threads = 0;
    const std::string_view thread_text(argv[3]);
    const auto parsed = std::from_chars(thread_text.data(), thread_text.data() + thread_text.size(), threads);
    if (parsed.ec != std::errc{} || parsed.ptr != thread_text.data() + thread_text.size() || threads == 0)
        fail("threads must be a positive integer");
    const fs::path manifest = argv[1];
    const fs::path output = argv[2];
    const std::vector<fs::path> paths = read_manifest(manifest);

    // A large first-seen filter makes accidental promotion of singleton sequencing
    // errors rare even on the full 2.7 Gbp input. The smaller second filter contains
    // only kmers observed at least twice (plus conservative Bloom false positives).
    constexpr size_t seen_bytes = size_t{1} << 29;
    constexpr size_t repeated_bytes = size_t{1} << 27;
    std::cerr << "pass 1: detecting repeated " << K << "-mers with "
              << (seen_bytes + repeated_bytes) / (1 << 20) << " MiB filters\n";
    auto seen = std::make_unique<Bloom>(seen_bytes);
    auto repeated = std::make_unique<Bloom>(repeated_bytes);
    const uint64_t bases = process_fastqs(paths, threads,
        [&](const std::string &sequence, const std::string &quality) {
            for_each_kmer(sequence, quality, [&](uint64_t key) {
                seen->observe_and_promote(key, *repeated);
            });
        });
    seen.reset();
    const double estimate = repeated->estimated_items();
    size_t requested = static_cast<size_t>(std::max(1048576.0, estimate * 1.6 + 100000.0));
    const size_t maximum = size_t{1} << 30; // 9 GiB table at most, within the 16 GiB class.
    requested = std::min(requested, maximum);
    std::cerr << "pass 1: " << bases << " bases; approximately " << static_cast<uint64_t>(estimate)
              << " candidate kmers; allocating " << std::bit_ceil(requested) << " slots\n";

    KmerTable table(requested);
    std::cerr << "pass 2: exact counting\n";
    process_fastqs(paths, threads,
        [&](const std::string &sequence, const std::string &quality) {
            for_each_kmer(sequence, quality, [&](uint64_t key) {
                if (repeated->contains(key)) table.increment(key);
            });
        });
    repeated.reset();
    std::cerr << "pass 2: retained " << table.filled() << " candidate kmers\n";
    std::cerr << "solid kmer threshold: " << SOLID_MINIMUM << "\n";
    const auto histogram = table.histogram();
    std::cerr << "spectrum:";
    for (unsigned i = 1; i < histogram.size(); ++i) std::cerr << ' ' << i << ':' << histogram[i];
    std::cerr << "\n";
    std::cerr << "removing bounded low-support error bubbles and tips\n";
    const uint64_t removed = clean_short_errors(table, threads);
    std::cerr << "cleaning: removed " << removed << " kmer edges\n";
    std::cerr << "compacting unambiguous graph paths\n";
    std::vector<std::string> contigs = compact_graph(table, threads);
    write_fasta(output, contigs);
    return 0;
}
