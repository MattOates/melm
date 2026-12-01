#!/usr/bin/env bash
# Build the single-file, pure-Perl melm attached to GitHub releases: bin/melm
# with lib/ and every CPAN dependency fatpacked in, so it runs with nothing
# but core Perl installed.
#
#   dev/build-fatpack.sh [OUTPUT]        (default: .fatpack/melm)
#
# Needs cpanm, App::FatPacker, local::lib (for lib::core::only) and python3.
# Build with the oldest supported Perl (5.20) so the bundle doesn't rely on
# anything newer.
set -euo pipefail

for module in App::FatPacker lib::core::only; do
    perl -M"$module" -e 1 2>/dev/null \
        || { echo "ERROR: $module is needed: cpanm App::FatPacker local::lib" >&2; exit 1; }
done

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
out=${1:-.fatpack/melm}
case "$out" in /*) ;; *) out="$root/$out" ;; esac

work="$root/.fatpack/work"
rm -rf -- "$work" "$root/fatlib"
mkdir -p "$work" "$(dirname "$out")"

echo "==> Installing dependencies into .fatpack/local"
# --local-lib-contained ignores anything already installed outside core Perl,
# so every dependency gets a .packlist that fatpack can bundle from.
cpanm --notest --quiet --local-lib-contained "$root/.fatpack/local" --installdeps .
export PERL5LIB="$root/.fatpack/local/lib/perl5:$root/lib"

echo "==> Tracing modules used at compile time"
fatpack trace --to="$work/trace" bin/melm

echo "==> Tracing modules loaded at run time (download, list, mask, assign)"
dev/exercise-melm.sh perl -I"$root/dev/lib" -MMelmRuntimeTrace="$work/trace" "$root/bin/melm" > /dev/null
sort -u -o "$work/trace" "$work/trace"

# Compiled (XS) modules that are only used when available and have a core
# Perl fallback, so they are left out of the bundle:
#   Clone            - BioPerl's Bio::Root::Root falls back to core Storable
#   Cpanel::JSON::XS - ELM::Library falls back to core JSON::PP
optional_xs='^(Clone|Cpanel/JSON/XS)\.pm$'
grep -Ev "$optional_xs" "$work/trace" > "$work/trace.bundle" || true

# Never bundle modules that ship with Perl 5.20 (the oldest supported). cpanm
# may install newer copies of them (e.g. Encode, List::Util) as dependencies,
# but the single file must use the running Perl's own core modules.
perl -MModule::CoreList -ne '
    chomp; (my $module = $_) =~ s{\.pm\z}{}; $module =~ s{/}{::}g;
    print "$_\n" unless Module::CoreList::is_core($module, undef, 5.020);
' "$work/trace.bundle" > "$work/trace"

echo "==> Collecting distributions"
# Whole distributions are bundled, as in earlier releases, so e.g. every
# BioPerl sequence format reader is available, not just FASTA.
fatpack packlists-for $(cat "$work/trace") > "$work/packlists"
sed 's#.*/auto/##; s#/\.packlist$##; s#/#::#g' "$work/packlists" | sort | tr '\n' ' '; echo
fatpack tree $(cat "$work/packlists")

# fatpack can only bundle pure Perl; compiled (XS) code would be left behind
xs=$(find fatlib -name '*.so' -o -name '*.bundle' -o -name '*.dll' | head -n 5)
if [ -n "$xs" ]; then
    echo "ERROR: compiled modules can't be fatpacked:" >&2; echo "$xs" >&2; exit 1
fi

echo "==> Packing $out"
fatpack file bin/melm > "$out"
chmod +x "$out"
rm -rf -- "$root/fatlib"

modules=$(grep -c '^\$fatpacked{' "$out")
echo "==> Built $out: $(wc -c < "$out" | tr -d ' ') bytes, $modules modules"

echo "==> Smoke testing with only core Perl modules"
dev/exercise-melm.sh perl -Mlib::core::only "$out"
