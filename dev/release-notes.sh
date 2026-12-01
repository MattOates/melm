#!/usr/bin/env bash
# Print the CHANGES.md section for a release tag, after checking the tag
# matches the version in the code and the section is ready to release.
#
#   dev/release-notes.sh v1.4.4
#
# CHANGES.md sections start with a "###<tag> (<date>)" heading.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
tag=${1:?usage: $0 TAG}

die() { echo "ERROR: $*" >&2; exit 1; }

[[ "$tag" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || die "tag '$tag' isn't of the form vMAJOR.MINOR.PATCH"

script_version=$(sed -n 's/^our \$VERSION = "\(v[0-9.]*\)";.*/\1/p' "$root/bin/melm")
for f in "$root"/lib/ELM.pm "$root"/lib/ELM/*.pm; do
    v=$(sed -n 's/^package [A-Za-z:]* \(v[0-9.]*\);.*/\1/p' "$f")
    [ "$v" = "$tag" ] || die "$(basename "$f") is version '$v', not $tag"
done
[ "$script_version" = "$tag" ] || die "bin/melm is version '$script_version', not $tag"

heading=$(grep -m1 -E "^###${tag//./\\.}( |$)" "$root/CHANGES.md") \
    || die "CHANGES.md has no '###$tag (date)' section"
case "$heading" in
    *[Uu]nreleased*) die "CHANGES.md still says '$heading', set the release date first" ;;
esac

awk -v h="$heading" '
    $0 == h { found = 1; next }
    found && /^###/ { exit }
    found { print }
' "$root/CHANGES.md" | sed -e 's/^   \* /* /'
