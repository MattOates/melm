#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
use autodie;
use feature 'say';
use Cwd 'abs_path';
use File::Basename 'dirname';
use File::Spec;

use Test::More tests => 10;

BEGIN {
    use_ok( 'ELM::Library' ) || say 'Bailing out, cannot find main ELM Library in the path';
}

diag( "Testing ELM::Library $ELM::Library::VERSION, Perl $], $^X" );

#Tests written for the 1.4.X API
like $ELM::Library::VERSION, qr/^v1.4/, 'We are testing the 1.4 API';

#Use the local distribution ELM data
my $lib = ELM::Library->new(elm_lib_path => File::Spec->catfile(dirname(abs_path(__FILE__)), '..', '.elm.json'));

isa_ok $lib, 'ELM::Library', 'Managed to instantiate a library object';

ok $lib->classes_version eq '1.4', 'Parsed the classes version correctly';

ok $lib->instances_version eq '1.4', 'Parsed the instances version correctly';

is $lib->go_terms_version, '1.0', 'Bundled library includes GO term data';

#Sanity check the bundled snapshot (ELM download of 2026-12-01) rather than exact counts,
#so refreshing .elm.json doesn't need a test change unless something is badly wrong
my $elms = $lib->elms;
cmp_ok scalar(keys %$elms), '>=', 300, 'Has a full set of ELM classes';
is scalar(grep { !defined $_->{regex} } values %$elms), 0, 'Every class has a regex';
my @instances = map { @{ $_->{instances} // [] } } values %$elms;
cmp_ok scalar(@instances), '>=', 4000, 'Has a full set of ELM instances';
is scalar(grep { !$_->{seq} or !$_->{logic} } @instances), 0, 'Every instance has a sequence and logic';
