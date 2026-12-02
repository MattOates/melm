#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
use Test::More;

unless ( $ENV{RELEASE_TESTING} ) {
    plan( skip_all => "Author tests not required for installation" );
}

my $min_tcm = 0.9;
eval "use Test::CheckManifest $min_tcm";
plan skip_all => "Test::CheckManifest $min_tcm required" if $@;

# Ignore VCS files, coverage output and local Module::Build artifacts
ok_manifest({filter => [
    qr/\.git/, qr/cover_db/,
    qr{/local/},                  # where CI installs CPAN dependencies
    qr{/\.fatpack/}, qr{/fatlib/}, # single-file release builds
    qr{/rust/},                   # the Rust port, not part of the Perl distribution
    qr{/_build/}, qr{/blib/}, qr{/Build(?:\.bat)?$}, qr{/MYMETA\.}, qr{/ELM-[^/]*$},
]});
