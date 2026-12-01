#!/usr/bin/env bash
# Run melm end to end and check its output: download the ELM library over
# HTTP (from a local mock of elm.eu.org), list it, then mask and assign
# motifs with and without filters. Used to trace modules for the fatpack
# build and to smoke test the built single-file melm.
#
#   dev/exercise-melm.sh MELM_COMMAND...
#
# e.g. the built fatpack with only core Perl modules available:
#   dev/exercise-melm.sh perl -Mlib::core::only .fatpack/melm
#
# Needs python3 (to serve the mock site).
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
melm=("$@")
[ ${#melm[@]} -gt 0 ] || { echo "usage: $0 MELM_COMMAND..." >&2; exit 2; }

work=$(mktemp -d "${TMPDIR:-/tmp}/melm-exercise.XXXXXX")
server_pid=""
cleanup() {
    if [ -n "$server_pid" ]; then kill "$server_pid" 2>/dev/null || true; fi
    case "$work" in */melm-exercise.*) rm -rf -- "$work" ;; esac
}
trap cleanup EXIT

# A mock elm.eu.org on a free local port
perl -I"$root/t/lib" "$root/dev/mock-elm-site.pl" "$work/site"
python3 -u -m http.server 0 --bind 127.0.0.1 --directory "$work/site" > "$work/server.log" 2>&1 &
server_pid=$!
port=""
for _ in $(seq 100); do
    port=$(sed -n 's/.*port \([0-9][0-9]*\).*/\1/p' "$work/server.log" | head -n 1)
    [ -n "$port" ] && break
    sleep 0.1
done
[ -n "$port" ] || { echo "mock ELM site failed to start:" >&2; cat "$work/server.log" >&2; exit 1; }

export MELM_ELM_URL="http://127.0.0.1:$port"
export HOME="$work/home"
mkdir -p "$HOME"
printf '>seq1\nMPAAPKPLLPKKA\n' > "$work/test.fa"

failures=0
check() { # check NAME EXPECTED_REGEX -- melm args...
    local name=$1 expect=$2; shift 3
    local out
    if ! out=$("${melm[@]}" "$@" 2>"$work/stderr"); then
        echo "FAIL $name: exited non-zero" >&2; cat "$work/stderr" >&2; failures=$((failures + 1)); return
    fi
    if printf '%s\n' "$out" | grep -Eq -- "$expect"; then
        echo "ok   $name"
    else
        echo "FAIL $name: output did not match /$expect/" >&2
        printf '%s\n' "$out" | head -n 20 >&2; cat "$work/stderr" >&2
        failures=$((failures + 1))
    fi
}

check 'help'                       'melm.* - mELM masking'                    -- --help
check 'download library over HTTP' $'^ELME000001\tTEST\tTEST_PxxP\t'        -- --update --list-classes
[ -s "$HOME/.elm.json" ] && echo "ok   library cached as ~/.elm.json" \
    || { echo "FAIL library was not cached" >&2; failures=$((failures + 1)); }
check 'list instances'             $'^ELMI000002\tTEST_PxxP\tP00002\t'       -- --list-instances
check 'soft mask motif free'       '^mPAAPkPLLPKKa$'                         -- "$work/test.fa"
check 'hard mask motifs'           '^MxxxxKxxxxxxA$'                         -- --hard-mask --mask-motifs "$work/test.fa"
check 'assign TSV'                 $'^seq1\tTEST_PxxP\t7\t10\tPLLP\t'        -- --assign "$work/test.fa"
check 'assign GFF3'                'ID=1;Name=TEST_[A-Za-z]+;Alias=ELME00000' -- --assign --GFF3 "$work/test.fa"
check 'logic + organism filters'   $'\tTEST_PxxP\t7\t10\tPLLP\t'             -- --assign -l -o sapiens "$work/test.fa"
check 'GO filter'                  $'\tTEST_KK\t11\t12\tKK\t'                -- --assign -g 0005634 "$work/test.fa"

if [ "$failures" -gt 0 ]; then
    echo "$failures check(s) failed" >&2
    exit 1
fi
echo "All checks passed"
