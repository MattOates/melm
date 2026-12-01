#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use Test::More;
use File::Temp qw(tempdir);
use File::Spec;
use Data::Dumper;
use JSON::PP ();
use FindBin;
use lib "$FindBin::Bin/lib";

use MockELMServer;
use ELM::Library;
use TestELM qw(fixture_elms);

sub slurp($path) { open my $fh, '<:raw', $path or die "$path: $!"; local $/; <$fh> }
sub spew($path, $text) { open my $fh, '>:raw', $path or die "$path: $!"; print $fh $text; close $fh }
# Run code with STDERR silenced (the library reports progress there), returning its result
sub quietly($code) {
    local $SIG{__WARN__} = sub {};
    open my $saved, '>&', \*STDERR or die $!;
    open STDERR, '>', File::Spec->devnull or die $!;
    my $result = eval { $code->() };
    my $error = $@;
    open STDERR, '>&', $saved or die $!;
    die $error if $error;
    return $result;
}

# An old melm cache as written by Data::Dumper
sub legacy_cache($elms = fixture_elms()) {
    local $Data::Dumper::Terse = 1;
    return Dumper(['1.4', '1.4', $elms, '1.0']);
}

subtest 'an old ~/.elm.dat is converted to ~/.elm.json without downloading' => sub {
    my $home = tempdir(CLEANUP => 1);
    local $ENV{HOME} = $home;
    local $ENV{MOCK_ELM_LOG} = "$home/fetches.log";
    spew("$home/.elm.dat", legacy_cache());

    my $lib = quietly(sub { ELM::Library->new });
    ok -e "$home/.elm.json", 'JSON cache written';
    ok !-e "$home/fetches.log", 'nothing downloaded';
    ok -e "$home/.elm.dat", 'old cache left in place';
    is_deeply $lib->elms, fixture_elms(), 'library data carried over';
    is $lib->go_terms_version, '1.0', 'versions carried over';

    my $json = JSON::PP->new->decode(slurp("$home/.elm.json"));
    is $json->{format}, 'melm-elm-library', 'cache identifies its format';
    is $json->{format_version}, 1, 'and its version';
    is_deeply $json->{elms}, fixture_elms(), 'cache holds the library';

    my $again = quietly(sub { ELM::Library->new });
    is_deeply $again->elms, fixture_elms(), 'JSON cache loads back';
};

subtest 'converting an old cache cannot run code' => sub {
    my $home = tempdir(CLEANUP => 1);
    my $marker = "$home/pwned";
    local $ENV{HOME} = $home;
    local $ENV{MOCK_ELM_LOG};
    spew("$home/.elm.dat", qq{system("touch $marker"); unlink("$home/.elm.dat"); } . legacy_cache());
    my $lib = eval { quietly(sub { ELM::Library->new }) };
    like $@, qr/unreadable or corrupt/, 'refused as corrupt';
    ok !-e $marker, 'embedded code did not run';
    ok -e "$home/.elm.dat", 'file not touched';
};

subtest 'bad caches give actionable errors' => sub {
    my $dir = tempdir(CLEANUP => 1);
    spew("$dir/corrupt.json", '{"elms": ');
    eval { quietly(sub { ELM::Library->new(elm_lib_path => "$dir/corrupt.json", legacy_lib_path => undef) }) };
    like $@, qr/unreadable or corrupt, delete it and run `melm --update`/, 'truncated JSON';

    spew("$dir/future.json", JSON::PP->new->encode({ format => 'melm-elm-library', format_version => 99, elms => {} }));
    eval { quietly(sub { ELM::Library->new(elm_lib_path => "$dir/future.json", legacy_lib_path => undef) }) };
    like $@, qr/written by a newer melm/, 'newer format version';
};

subtest 'cache output is stable and ASCII' => sub {
    my $home = tempdir(CLEANUP => 1);
    local $ENV{HOME} = $home;
    local $ENV{MOCK_ELM_LOG};
    my $lib = quietly(sub { ELM::Library->new->fetch_if_missing });   # fetched from the mock server
    my $first = slurp("$home/.elm.json");
    unlike $first, qr/[^\x00-\x7f]/, 'plain ASCII despite unicode descriptions';
    quietly(sub { $lib->update(force => 1) });
    is slurp("$home/.elm.json"), $first, 're-writing the same data gives an identical file';
};

done_testing();
