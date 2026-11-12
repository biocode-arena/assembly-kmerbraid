#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo "usage: $0 <manifest.tsv> <out.fa> <threads>" >&2
  exit 2
fi
here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
exec "$here/bin/community_assembler" "$1" "$2" "$3"

