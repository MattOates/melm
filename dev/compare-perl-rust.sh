#!/usr/bin/env bash
# Check the Rust melm gives the same results as the Perl melm: runs both on
# the same seeded random proteins with the bundled ELM library (.elm.json)
# across a range of options (including ANCHOR filters, via a fake anchor),
# with the Rust version on 1 and on 4 threads, and compares their output.
# Output order isn't compared (Perl's follows hash order) and nor are GFF3
# ID numbers.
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
    }
    print ">empty a protein with no sequence\n";' > "$work/proteins.fa"

# A fake ANCHOR: binding (MoRF) region 20-60, residues 1-120 disordered
mkdir -p "$work/bin"
cat > "$work/bin/anchor" <<'ANCHOR'
#!/usr/bin/env perl
use strict; use warnings;
my %args = @ARGV;
die "bad datapath\n" unless defined $args{'-d'} and -d $args{'-d'};
my $seq = join '', grep { !/^>/ } <STDIN>; $seq =~ s/\s//g;
print "# ANCHOR fake\n# Predicted binding regions\n#\tNr.\tStart\tEnd\tLength\n#\t1\t20\t60\t41\n#\n";
my $i = 0;
printf "   %d %s 0.5 0 %s 0 0 0 0\n", ++$i, $_, $i <= 120 ? '0.9' : '0.1' for split //, $seq;
ANCHOR
chmod +x "$work/bin/anchor"
export PATH="$work/bin:$PATH"

normalise() { sed 's/ID=[0-9]*;//' | LC_ALL=C sort; }
failures=0
compare() { # compare ARGS...
    local name="melm $*"
    perl -I"$root/lib" "$root/bin/melm" "$@" 2>/dev/null | normalise > "$work/perl.out" || true
    if [ ! -s "$work/perl.out" ]; then
        echo "FAIL $name: Perl melm produced no output" >&2; failures=$((failures + 1)); return
    fi
    local threads
    for threads in 1 4; do
        MELM_THREADS=$threads "$rust" "$@" 2>/dev/null | normalise > "$work/rust.out" || true
        if ! cmp -s "$work/perl.out" "$work/rust.out"; then
            echo "FAIL $name (Rust on $threads thread(s))" >&2
            diff "$work/perl.out" "$work/rust.out" | head -n 10 >&2 || true
            failures=$((failures + 1)); return
        fi
    done
    echo "ok   $name ($(wc -l < "$work/rust.out" | tr -d ' ') lines)"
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
compare -a -D "$fa"
compare -a -M -l "$fa"
compare -D -m "$fa"

if [ "$failures" -gt 0 ]; then
    echo "$failures comparison(s) differ" >&2
    exit 1
fi
echo "Rust and Perl melm agree"
