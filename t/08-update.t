#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use utf8;
use Test::More;
use File::Temp qw(tempdir);
use File::Spec;
use FindBin;
use lib "$FindBin::Bin/lib";

use MockELMServer;
use ELM;
use ELM::Library;

sub fetches($log) {
    return 0 unless -e $log;
    open my $fh, '<', $log or die $!;
    my @urls = <$fh>;
    return scalar grep { /elms_index/ } @urls;
}

my $home = tempdir(CLEANUP => 1);
my $cache = File::Spec->catfile($home, '.elm.json');
local $ENV{MOCK_ELM_LOG} = File::Spec->catfile($home, 'fetches.log');
local $ENV{HOME} = $home; # never pick up (or convert) a real ~/.elm.dat

subtest 'constructing a library never downloads' => sub {
    my $lib = ELM::Library->new(elm_lib_path => $cache);
    is fetches($ENV{MOCK_ELM_LOG}), 0, 'no download from new()';
    ok !$lib->is_loaded, 'nothing loaded without a cache';
    ok !-e $cache, 'no cache written';
};

subtest 'fetch_if_missing fetches and parses the library once' => sub {
    my $lib = ELM::Library->new(elm_lib_path => $cache);
    is $lib->fetch_if_missing, $lib, 'returns the library for chaining';
    is fetches($ENV{MOCK_ELM_LOG}), 1, 'library fetched when missing';
    ok $lib->is_loaded, 'and loaded';
    $lib->fetch_if_missing;
    is fetches($ENV{MOCK_ELM_LOG}), 1, 'not fetched again once loaded';
    $lib->update;
    is fetches($ENV{MOCK_ELM_LOG}), 1, 'a second update in the same run does not download again';
    $lib->update(force => 1);
    is fetches($ENV{MOCK_ELM_LOG}), 2, 'force => 1 downloads again';

    open my $log, '<', $ENV{MOCK_ELM_LOG} or die $!;
    my @urls = map { chomp; $_ } <$log>;
    is scalar(@urls), 8, 'four ELM files fetched per update';
    # elm.eu.org's TLS certificate expired in 2021, so HTTPS fails verification;
    # plain HTTP is used deliberately until ELM fixes it
    is_deeply [ grep { !m{^http://elm\.eu\.org/} } @urls ], [], 'ELM downloads use plain HTTP';

    is $lib->classes_version, '1.4', 'classes version';
    is $lib->instances_version, '1.4', 'instances version (CRLF stripped)';
    is $lib->go_terms_version, '1.4', 'GO terms version';
    my $pxxp = $lib->elms->{TEST_PxxP};
    is $pxxp->{regex}, 'P..P', 'regex parsed';
    is $pxxp->{probability}, '0.001', 'probability parsed';
    is $pxxp->{description}, 'Recognised by β-propeller domains (Krüger)', 'unicode description parsed';
    is_deeply [ map { [ @$_{qw(logic seq organism)} ] } @{ $pxxp->{instances} } ],
        [ ['FP', 'PAAP', 'Mus musculus'], ['TP', 'PLLP', 'Homo sapiens'] ],
        'instances with sequences cut from the FASTA';
    is_deeply $lib->elms->{TEST_KK}{go_terms}, [ { go_id => '0005634', go_term => 'nucleus' } ], 'GO terms parsed';
};

subtest 'cache file round trips' => sub {
    open my $fh, '<:raw', $cache or die $!;
    my $raw = do { local $/; <$fh> };
    unlike $raw, qr/[^\x00-\x7f]/, 'cache is plain ASCII';
    ok !-e "$cache.bak", 'no backup left behind';
    ok !(grep { /\.new\./ } glob("$home/*")), 'no temp files left behind';

    my $before = fetches($ENV{MOCK_ELM_LOG});
    my $lib = ELM::Library->new(elm_lib_path => $cache);
    is fetches($ENV{MOCK_ELM_LOG}), $before, 'existing cache loaded without downloading';
    is $lib->elms->{TEST_PxxP}{description}, 'Recognised by β-propeller domains (Krüger)', 'unicode survives the round trip';
    is $lib->go_terms_version, '1.4', 'GO version survives the round trip';
};

subtest 'failed download leaves the existing cache intact' => sub {
    open my $fh, '<:raw', $cache or die $!;
    my $original = do { local $/; <$fh> };
    close $fh;
    local $MockELMServer::RESPONSES{'goterms.tsv'};
    delete $MockELMServer::RESPONSES{'goterms.tsv'};
    my $lib = ELM::Library->new(elm_lib_path => $cache);
    ok !eval { $lib->update(force => 1); 1 }, 'update dies when a download fails';
    open $fh, '<:raw', $cache or die $!;
    is do { local $/; <$fh> }, $original, 'cache file unchanged';
};

subtest 'melm --update on first run downloads once' => sub {
    plan skip_all => 'Bio::SeqIO required for CLI tests' unless eval { require Bio::SeqIO; 1 };
    my $melm = File::Spec->catfile($FindBin::Bin, '..', 'bin', 'melm');
    my $lib  = File::Spec->catdir($FindBin::Bin, '..', 'lib');
    for my $case (
        [ 'first run --update',           [ '--update', '--list-classes' ], 1 ],
        [ '--update with -g and GO data', [ '--update', '-g', '0005634', '--list-classes' ], 1 ],
        [ 'first run without --update',   [ '--list-classes' ], 1 ],
    ) {
        my ($name, $args, $expected) = @$case;
        my $fresh = tempdir(CLEANUP => 1);
        local $ENV{HOME} = $fresh;
        local $ENV{MOCK_ELM_LOG} = "$fresh/fetches.log";
        local $ENV{PERL5OPT} = join ' ', grep { defined } $ENV{PERL5OPT}, "-I$FindBin::Bin/lib", '-MMockELMServer';
        my $out = `'$^X' -I'$lib' '$melm' @$args 2>/dev/null`;
        is $? >> 8, 0, "$name: exits cleanly";
        is fetches("$fresh/fetches.log"), $expected, "$name: library downloaded once";
        like $out, qr/^ELME000001\tTEST\tTEST_PxxP\t/m, "$name: fresh classes listed";
    }
};

subtest 'MELM_ELM_URL points downloads at a mirror' => sub {
    my $dir = tempdir(CLEANUP => 1);
    local $ENV{MELM_ELM_URL} = 'http://mirror.example.org/elm/';
    local $ENV{MOCK_ELM_LOG} = "$dir/fetches.log";
    my $lib = ELM::Library->new(elm_lib_path => "$dir/.elm.json", legacy_lib_path => undef);
    is $lib->elm_base_url, 'http://mirror.example.org/elm', 'base URL from the environment, trailing slash removed';
    $lib->update;
    open my $log, '<', "$dir/fetches.log" or die $!;
    my @urls = <$log>;
    is scalar(grep { m{^http://mirror\.example\.org/elm/} } @urls), 4, 'all four files fetched from the mirror';
};

done_testing();
