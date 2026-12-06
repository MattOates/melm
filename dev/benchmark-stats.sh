#!/usr/bin/env bash
# Benchmark ELM match scores against ELM's annotated instances, using the
# bundled library (.elm.json) and the instance proteins' sequences.
#
#   dev/benchmark-stats.sh [INSTANCE_PROTEINS.fasta] [ostinato bench stats options...]
#
# The FASTA is ELM's instances.fasta (http://elm.eu.org/instances.fasta?q=*);
# it's downloaded (to .fatpack/, which git ignores) if not given. Options:
# --window N (default 30), --shuffles N (default 99), --out matches.tsv.
# See rust/BENCHMARK.md for the method and results.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
proteins=${1:-}
[ $# -gt 0 ] && shift
if [ -z "$proteins" ]; then
    proteins="$root/.fatpack/elm-instances.fasta"
    if [ ! -s "$proteins" ]; then
        mkdir -p "$(dirname "$proteins")"
        base=${MELM_ELM_URL:-http://elm.eu.org}
        echo "Downloading ELM instance proteins from $base" >&2
        curl -fsSL "${base%/}/instances.fasta?q=*" -o "$proteins"
    fi
fi
(cd "$root/rust" && cargo build --release --quiet --bin ostinato)
"$root/rust/target/release/ostinato" bench stats "$root/.elm.json" "$proteins" "$@"
