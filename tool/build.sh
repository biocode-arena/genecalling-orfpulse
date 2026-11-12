#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
g++ -O3 -std=c++17 -fopenmp "$DIR/orfpulse.cpp" -o "$DIR/orfpulse"
