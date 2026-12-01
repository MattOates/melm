#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use Test::More;
use Storable qw(dclone);
use FindBin;
use lib "$FindBin::Bin/lib";

use ELM;
use TestELM qw(fixture_library);

my $lib = fixture_library();

sub matches($elm, $name, $seq) {
    my $res = $elm->assign_elm($name, $seq) // [];
    return [ map { [ @$_[1, 2, 3] ] } @$res ];
}

subtest 'overlapping motif instances are all reported' => sub {
    my $elm = ELM->new(library => $lib);
    is_deeply matches($elm, 'TEST_PxxP', 'PPLPPLPP'),
        [[1, 4, 'PPLP'], [2, 5, 'PLPP'], [4, 7, 'PPLP'], [5, 8, 'PLPP']],
        'every start position is tried';
};

subtest 'logic filter excludes known false positives only' => sub {
    my $before = dclone($lib->elms);
    my $elm = ELM->new(library => $lib, logic_filter => 1);
    is_deeply matches($elm, 'TEST_PxxP', 'MPAAPKPLLPK'), [[7, 10, 'PLLP']],
        'FP instance sequence removed, TP instance sequence kept';
    is_deeply $lib->elms, $before, 'library instance data is not modified by filtering';
};

subtest 'organism filter still works alongside the logic filter' => sub {
    my $elm = ELM->new(library => $lib, logic_filter => 1, organism_filter => 'sapiens');
    is_deeply matches($elm, 'TEST_PxxP', 'MPAAPKPLLPK'), [[7, 10, 'PLLP']], 'TP human instance found';
    $elm = ELM->new(library => $lib, organism_filter => 'Drosophila');
    is_deeply matches($elm, 'TEST_PxxP', 'MPLLPK'), [], 'no matches for an unobserved organism';
};

subtest 'GO filter' => sub {
    my $elm = ELM->new(library => $lib, go_filter => '0005634');
    my @ass = $elm->assign_all_elms('PKKP');
    is_deeply [ sort map { $_->[0] } map {@$_} @ass ], ['TEST_KK'], 'only classes with the GO term';
};

# PKKP: TEST_PxxP covers 1-4, TEST_KK covers 2-3, so per residue counts are [1,2,2,1]
subtest 'num_elms threshold applies to masking in both directions' => sub {
    my $seq = 'PKKP';
    for my $case (
        [1, 1, []],                 # everything has >=1 ELM, nothing motif free
        [1, 0, [[1, 4]]],
        [2, 1, [[1, 1], [4, 4]]],   # residues with fewer than 2 ELMs
        [2, 0, [[2, 3]]],           # residues with at least 2 ELMs
        [3, 1, [[1, 4]]],
    ) {
        my ($n, $invert, $expected) = @$case;
        my $elm = ELM->new(library => $lib, num_elms_threshold => $n);
        my @ass = $elm->assign_all_elms($seq);
        is_deeply $elm->collapse_assignment($seq, \@ass, invert => $invert), $expected,
            "num_elms=$n invert=$invert";
    }
    my $default = ELM->new(library => $lib, num_elms_threshold => undef);
    my @dass = $default->assign_all_elms($seq);
    is_deeply $default->collapse_assignment($seq, \@dass, invert => 0), [[1, 4]], 'undef threshold defaults to 1';

    my $elm = ELM->new(library => $lib, num_elms_threshold => 2);
    my @ass = $elm->assign_all_elms($seq);
    is $elm->mask($seq, $elm->collapse_assignment($seq, \@ass, invert => 1)), 'pKKp', 'soft mask';
    is $elm->mask($seq, $elm->collapse_assignment($seq, \@ass, invert => 1), hard_mask => 1), 'xKKx', 'hard mask';
};

subtest 'ELM defaults' => sub {
    my $elm = ELM->new(library => $lib);
    is $elm->num_elms_threshold, 1, 'num_elms_threshold defaults to 1';
    isa_ok $elm->anchor, 'ELM::Anchor';
    is ref $elm->_regex_cache, 'HASH', 'caches are lazily created attributes';
    isnt $elm->_regex_cache, ELM->new(library => $lib)->_regex_cache, 'and not shared between objects';
};

done_testing();
