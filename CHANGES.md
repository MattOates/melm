###v1.4.5 (unreleased)
   * Copyright notices updated to 2014-2026; README usage section brought in line with melm --help (-o, --GFF3)
   * Rust port of melm in rust/ with the same command line interface and output, sharing ~/.elm.json; about 10x faster single threaded, and multi-threaded over sequences (MELM_THREADS, default one per CPU): 34s in Perl vs 1s on 4 cores. Checked against the Perl version in CI (dev/compare-perl-rust.sh). Not yet part of releases

###v1.4.4 (2026-12-01)
   * Fixed ANCHOR MoRF/disorder filtering (-M/-D), which crashed; ANCHOR now runs once per sequence instead of once per ELM class
   * Fixed --logic-filter overwriting instance data and excluding true positive matches
   * Fixed -o clashing with -g, and short flags differing only by case (-d/-D, -m/-M, -c/-C, -u/-U, -g/-G) being confused
   * Fixed --upgrade crashing; it now backs up the old script and replaces it atomically
   * Fixed --num-elms having no effect when masking motif free regions
   * Fixed GFF3 Alias and --list-classes/--list-instances headers printing Perl object addresses
   * Overlapping motif matches are now all reported
   * Added unit and CLI tests
   * Fixed the ELM library being downloaded twice on first run with --update (and with --update -g on an old cache)
   * ELM::Library->new no longer downloads; use fetch_if_missing() or update(). ELM->new still fetches a missing library on first use
   * Release pipeline: pushing a version tag builds the single-file (fatpacked) melm, smoke tests it with only core Perl (including downloading ELM data, which the v1.4.3 file could not do as Net::HTTP was not bundled), and publishes it with an ELM library snapshot and checksums. See RELEASING.md
   * Downloads use core Perl's HTTP::Tiny instead of LWP, so melm no longer depends on LWP (modern LWP needs compiled modules and can't be bundled into the single-file release)
   * --upgrade now downloads the latest release's single-file melm instead of bin/melm from master; MELM_ELM_URL can point downloads at an ELM mirror
   * Tidied the object model: ELM::Anchor uses a plain Class::Tiny default instead of a hand written accessor, checks its data path exists, and attributes are documented
   * ELM cache is now written atomically, as sorted plain ASCII; version lines with CRLF endings are parsed correctly
   * Bundled ELM library refreshed from the 2026-12-01 ELM download: 353 classes, 4277 instances, and now GO terms (was the 2016 snapshot with 251 classes and no GO data)
   * ELM library cache is now JSON (~/.elm.json, bundled as .elm.json) instead of Perl code loaded with eval (~/.elm.dat). An existing ~/.elm.dat is converted automatically on first run without executing it. Loading is ~20x faster with Cpanel::JSON::XS installed
   * Faster assignment: regexes compiled once, false positive lookups cached per class, GO/organism filters checked once per class instead of per match, cheaper motif scoring
   * Replaced Travis CI with GitHub Actions (Perl 5.20-5.42 on Linux, plus macOS), with coverage via Coveralls
   * Build.PL is now the single build file: AGPL-3 license (was wrongly LGPL-3), Perl 5.20 minimum, no author tooling forced on users; removed the stale Makefile.PL

###2019-05-17
   * Updated timeout so that downloads from ELM.eu.org are more likely to succeed.
   * Cut a new maintenance release 1.4.3

###2016-07-05
    * Majority of refactor complete

###2016-06-25
   * Huge refactor into split packages allowing more ELM based tools, releases now are fatpack

###2016-05-23
   * Removed bitrot due to changes at ELM.eu.org and enabled support for v1.4 of ELM

###2014-09-10
   * Allowed for the script to upgrade itself from GitHub and made it a bit more friendly to use

###2014-09-09
   * Integrated ANCHOR predictions if this is installed on the system (independent of OS)
   * Limit motif assignment to predicted binding regions (MoRF)
   * Limit motif assignment to predicted disordered regions

###2014-09-08
   * ELM instance downloading
   * False Positive logic filtering based on ELM instances library.
   * GFF3 and assignment output

###2014-09-05
   * Masking with only specific ELM classes included based on expect value and motif type

###2014-08-30
   * First features added.

