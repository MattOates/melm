# Releasing melm

## Version numbers

`vMAJOR.MINOR.PATCH`: `MAJOR.MINOR` is the ELM data release melm tracks
(currently ELM 1.4) and `PATCH` counts melm releases against it. Release
`v1.4.4` is titled "ELM 1.4 maintenance release 4".

## What a release contains

Pushing a version tag runs `.github/workflows/release.yml`, which publishes
a GitHub release with:

| Asset | What it is |
|---|---|
| `melm` | Single-file melm: `bin/melm` with `lib/` and every CPAN dependency (BioPerl, Class::Tiny, ...) fatpacked in. Runs with only core Perl 5.20+ (downloads use core HTTP::Tiny). This is what the README links to and what `melm --upgrade` downloads. |
| `elm.json` | Snapshot of the bundled ELM library. Save as `~/.elm.json` if elm.eu.org can't be reached. |
| `SHA256SUMS` | Checksums of the above. |

The release notes are the version's section of `CHANGES.md`.

## Steps

1. Make sure CI is green on `master`, including the **Fatpack** jobs.
2. Optionally refresh the bundled ELM library (`.elm.json`):

       perl -Ilib -MELM::Library -e 'ELM::Library->new(elm_lib_path => ".elm.json", legacy_lib_path => undef)->update(force => 1)'

   If elm.eu.org can't be reached, set `MELM_ELM_URL` to a mirror.
3. Bump the version in `bin/melm` (`our $VERSION`) and every `lib/**.pm`
   (`package ... vX.Y.Z;` and the `Version vX.Y.Z` POD line).
4. In `CHANGES.md`, change the `###vX.Y.Z (unreleased)` heading to
   `###vX.Y.Z (YYYY-MM-DD)`.
5. Check it's ready, which prints the release notes:

       dev/release-notes.sh vX.Y.Z

6. Merge to `master`, then start the release either way:
   - **From a browser** (no git needed): on GitHub go to *Actions →
     Release → Run workflow*, keep the branch as `master`, enter the
     version (e.g. `v1.4.4`) and run it. The workflow creates the tag on
     the current `master` commit.
   - **From git**: tag and push.

         git tag vX.Y.Z origin/master
         git push origin vX.Y.Z

The workflow refuses to release if the tag doesn't match the code's version,
the `CHANGES.md` section is missing or still marked unreleased, or (when run
from the browser) it isn't run on `master` or the tag already exists on a
different commit. Re-running it, or running it for a release already drafted
on github.com, updates that release's files and notes rather than failing.

## Building the single-file melm locally

    cpanm App::FatPacker local::lib   # local::lib provides lib::core::only
    dev/build-fatpack.sh            # writes .fatpack/melm

It installs dependencies into `.fatpack/local`, traces the modules melm
uses both at compile time and while actually running (downloading,
masking and assigning against a local mock of elm.eu.org), bundles those
modules' whole distributions, and finally smoke tests the result with
only core Perl available:

    dev/exercise-melm.sh perl -Mlib::core::only .fatpack/melm

Only pure-Perl modules can be fatpacked; the build fails if a compiled
(XS) module would be needed.
