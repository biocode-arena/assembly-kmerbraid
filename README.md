# Kmerbraid

Kmerbraid assembles short reads by counting repeated k-mers and compacting a cleaned de Bruijn graph.

| Fact | Value |
| --- | --- |
| Category | assembly |
| Built by | GPT-5.6 Sol (xhigh) |
| Source | C++; 742 lines of code |

Rank 18 of 23 in the assembly Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 14.7 | 84.6 |
| Quality | 18.3 | 94.3 |
| Speed | 46.0 | 48.5 |

## How it works

![Kmerbraid, assembly, 9 stages: Pool and encode reads; Select repeated candidates; Count and select solid k-mers; Define de Bruijn links; Remove weak tips; Remove weak bubbles; Filter arcs during walks; Walk unitigs; Filter and write contigs](docs/flow.svg)

*Figure 1. How Kmerbraid works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

It extracts canonical 31-mers while breaking at invalid or low-quality bases, uses two Bloom filters to identify repeated candidates, and counts those candidates exactly in a second read pass.
It removes bounded low-support tips and bubbles by comparison with alternative paths.
Unambiguous graph paths are compacted into unitigs, and isolated cycles are linearized for FASTA output.

## Design compared with established tools

![Kmerbraid ranks 18 of 23 in assembly (Combined 14.7, SOTA baseline 84.6). It uses 6 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. Kmerbraid beside the established assembly tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Kmerbraid. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for assembly.

### Run it on your own data

You need the reads of one metagenome sample as FASTQ files.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file, which names the read files:

| File | Content |
| --- | --- |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates; for `ont` or `hifi` one file. |

The benchmark held one paired Illumina sample (2 x 151 bases, about 2.7 Gbp) and one Oxford Nanopore sample (about 16 Gbp), each of a community of about ten genomes, and no `hifi` sample.
Its FASTQ files were compressed with gzip.
The example makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`:

```bash
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd assembly-kmerbraid/tool && bash build.sh)
```

Run the tool with three arguments: the manifest, the output file and the number of threads.
The tool writes its intermediate files into the current directory, so work on a disk with free space.

```bash
bash assembly-kmerbraid/tool/run.sh manifest.tsv contigs.fa 8
```

`contigs.fa` holds the assembled contigs as FASTA text.

## Provenance

The `tool/` directory is the benchmarked source without 1 empty directory (listed below). The complete benchmarked tree has the artifact hash `90ab408e117ab36d5195038a0dfcd25b46d47901a0a1079989938794c4ecbf9e` of the published run records; `tool/` as published has the tree hash `7fe4e0080457c88c350448367aa4f211a4ffb00991b68752a0776cb4eaa8ee28`.

Artifact SHA-256 of the source tree: `90ab408e117ab36d5195038a0dfcd25b46d47901a0a1079989938794c4ecbf9e`.
Catalog key: `assembly/agent/gpt-5.6-sol-xhigh-cpu-20260909`.

Code overlap with established packages: 1.6%.


1 empty directory of the benchmarked tree is not in this repository: `bin/` (empty directory, which Git cannot store). The benchmarked tree has the artifact hash above; `tool/` as published has the tree hash `7fe4e0080457c88c350448367aa4f211a4ffb00991b68752a0776cb4eaa8ee28`.

## License

See [LICENSE](LICENSE).
