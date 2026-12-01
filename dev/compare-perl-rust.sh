#!/usr/bin/env bash
# Check the Rust melm gives the same results as the Perl melm: runs both on
# the same seeded random proteins with the bundled ELM library (.elm.json)
# across a range of options, and compares their output. Output order isn't
# compared (Perl's follows hash order) and nor are GFF3 ID numbers.
#
#   dev/compare-perl-rust.sh [RUST_MELM]   (default rust/target/release/melm)
#
# Needs the Perl melm's dependencies (cpanm --installdeps .).
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
rust=${1:-$root/rust/target/release/melm}
work=$(mktemp -d "${TMPDIR:-/tmp}/melm-compare.XXXXXX")
cleanup() { case "$work" in */melm-compare.*) rm -rf -- "$work" ;; esac; }
trap cleanup EXIT

export HOME="$work/home"
mkdir -p "$HOME"
cp "$root/.elm.json" "$HOME/.elm.json"

# 300 proteins of 50-800 residues, with roughly eukaryotic composition
perl -e '
    srand(20261201);
    my @aa = split //, "AAAAAACDDDDEEEEEEEFGGGGGGHHIIKKKKKLLLLLLMNNNPPPPPPPQQQQRRRRRSSSSSSSSTTTTTVVVWYY";
    for my $i (1 .. 300) {
        my $seq = join "", map { $aa[rand @aa] } 1 .. 50 + int rand 750;
        print ">protein$i test protein $i\n", join("\n", unpack "(A60)*", $seq), "\n";
    }' > "$work/proteins.fa"

normalise() { sed 's/ID=[0-9]*;//' | LC_ALL=C sort; }
failures=0
compare() { # compare ARGS...
    local name="melm $*"
    perl -I"$root/lib" "$root/bin/melm" "$@" 2>/dev/null | normalise > "$work/perl.out" || true
    "$rust" "$@" 2>/dev/null | normalise > "$work/rust.out" || true
    if [ ! -s "$work/perl.out" ]; then
        echo "FAIL $name: Perl melm produced no output" >&2; failures=$((failures + 1))
    elif cmp -s "$work/perl.out" "$work/rust.out"; then
        echo "ok   $name ($(wc -l < "$work/rust.out" | tr -d ' ') lines)"
    else
        echo "FAIL $name" >&2
        diff "$work/perl.out" "$work/rust.out" | head -n 10 >&2 || true
        failures=$((failures + 1))
    fi
}

fa="$work/proteins.fa"
compare --help
compare
compare --list-classes
compare --list-instances
compare --assign "$fa"
compare --assign --GFF3 "$fa"
compare -a -t LIG -E 0.001 "$fa"
compare -assign -type=MOD "$fa"
compare -a -l -o sapiens "$fa"
compare -a -g 0005634 "$fa"
compare -a -C 0.3 -P 0.001 "$fa"
compare -a -l --no-logic-filter "$fa"
compare "$fa"
compare -m -X "$fa"
compare --num-elms=3 "$fa"
compare -n 2 -m "$fa"

if [ "$failures" -gt 0 ]; then
    echo "$failures comparison(s) differ" >&2
    exit 1
fi
echo "Rust and Perl melm agree"
