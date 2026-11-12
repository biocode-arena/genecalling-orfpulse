#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <genome.fna> <out.gff3> [threads]" >&2
    exit 1
fi
GENOME="$1"
OUT="$2"
THREADS="${3:-8}"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -x "$DIR/orfpulse" ]; then
    "$DIR/build.sh" >&2
fi
exec "$DIR/orfpulse" "$GENOME" "$OUT" "$THREADS"
