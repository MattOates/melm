# melm in Rust

A Rust port of melm with the same command line interface: the same options
(short and long, including Getopt::Long's abbreviations, `--no-` negations
and single dash long options), the same `--help`, and the same output. It
shares the Perl version's ELM library cache, `~/.elm.json`, so the two can
be used interchangeably.

It builds to a single native binary with no runtime dependencies and is
much faster. Assigning 2,728 proteins (2.1 million residues) takes 34
seconds in Perl, 3.6 seconds in Rust on one thread and 1.0 second on four.

## ostinato

The same build also makes `ostinato`, a separate tool for repeated motifs:
repeat cassettes carrying ELM motifs in phase with their units, motif-
anchored arrays, low-complexity tracts, coiled coils and an end-to-end
architecture per protein. See [OSTINATO.md](OSTINATO.md), and
[BENCHMARK.md](BENCHMARK.md) for the benchmark of motif match statistics
(`ostinato bench stats`).

    ./target/release/ostinato PROTEINS.fasta --json out/
    python3 dev/plot-cassette.py out/*.json --out figures/

## Threads

Sequences are shared out between worker threads, one per CPU by default;
set `MELM_THREADS` to choose (e.g. `MELM_THREADS=1`). Every thread searches
all the ELM classes, with its own copy of each regex's search state, for the
sequences it takes. Output is written in input order, so it's the same
whatever the number of threads. With `--morf-filter`/`--disorder-filter`,
ANCHOR also runs for several sequences at once.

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
  proteins over a range of options (including the ANCHOR filters, with a
  fake ANCHOR), with Rust on 1 and on 4 threads, and checks they agree.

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
