#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
use Test::More;

unless ( $ENV{RELEASE_TESTING} ) {
    plan( skip_all => "Author tests not required for installation" );
}

# Ensure a recent version of Test::Pod
my $min_tp = 1.22;
eval "use Test::Pod $min_tp";
plan skip_all => "Test::Pod $min_tp required for testing POD" if $@;

# Check the script as well as the modules (the default only looks in lib/ or blib/)
all_pod_files_ok(all_pod_files(qw(lib bin)));
