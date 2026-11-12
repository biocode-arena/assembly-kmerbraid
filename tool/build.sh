#!/usr/bin/env bash
set -euo pipefail
here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
mkdir -p "$here/bin"
zlib_flag=-lz
if [[ -f /usr/lib64/libz.so ]]; then
  zlib_flag=/usr/lib64/libz.so
elif [[ -f /usr/lib/x86_64-linux-gnu/libz.so ]]; then
  zlib_flag=/usr/lib/x86_64-linux-gnu/libz.so
fi
${CXX:-g++} -O3 -DNDEBUG -std=c++20 -pthread -static-libstdc++ -static-libgcc \
  "$here/src/assembler.cpp" "$zlib_flag" -o "$here/bin/community_assembler"
