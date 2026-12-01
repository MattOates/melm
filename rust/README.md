# melm in Rust

A Rust port of melm with the same command line interface: the same options
(short and long, including Getopt::Long's abbreviations, `--no-` negations
and single dash long options), the same `--help`, and the same output. It
shares the Perl version's ELM library cache, `~/.elm.json`, so the two can
be used interchangeably.

It builds to a single native binary with no runtime dependencies, and
assigns motifs 8 to 16 times faster than the Perl version (2,728 proteins,
2.1 million residues: 34 seconds in Perl, 4 seconds in Rust).

## Building

    cd rust
    cargo build --release
    ./target/release/melm --help

## How it's checked

- `cargo test`: unit tests (library parsing, overlapping matches, anchors,
  scoring, masking, FASTA, ANCHOR output, option handling).
- `dev/exercise-melm.sh rust/target/release/melm`: the same end to end
  checks the Perl and single-file releases pass (download from a mock
  elm.eu.org, list, mask, assign, filters).
- `dev/compare-perl-rust.sh`: runs the Perl and Rust versions on the same
  proteins over a range of options and checks they agree.

All three run in CI.

## Differences from the Perl version

- **Sequence formats:** FASTA only. The Perl version reads any format
  BioPerl can guess.
- **Output order:** assignments are listed in ELM identifier order, so it
  is the same every run (the Perl version's order varies). GFF3 `ID`s are
  numbered in that order.
- **`--upgrade`:** not supported yet; it points you at the latest release.
- **Old `~/.elm.dat` caches** (from melm before v1.4.4) aren't converted. A
  fresh library is downloaded instead.
- **Regular expressions** use Rust's regex engine. It covers every feature
  ELM's class patterns use (character classes, bounded repeats,
  alternation, groups, `^`/`$` anchors); Perl-only features such as
  backreferences and lookaround aren't supported.
