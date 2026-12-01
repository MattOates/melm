#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";

use ELM;
use ELM::AminoAcids qw(score amino_prob);
use TestELM qw(fixture_library fixture_elms);

subtest 'score' => sub {
    my ($prob, $entropy, $rate) = score('PK');
    my $p = amino_prob('P');
    my $k = amino_prob('K');
    my $bits = sub ($x) { $x * (log(1 / $x) / log(2)) };
    is $prob, $p * $k, 'probability is the product of residue probabilities';
    is $entropy, $bits->($p) + $bits->($k), 'entropy sums residue self information';
    is $rate, $entropy / 2, 'entropy rate divides by length';
    is_deeply [score('PUK')], [$prob, $entropy, $entropy / 3], 'U is skipped but counts toward length';
    my @warnings;
    local $SIG{__WARN__} = sub { push @warnings, @_ };
    is_deeply [score('UU')], [1, 0, 0], 'all U sequence scores neutrally';
    is_deeply \@warnings, [], 'without warnings';
};

subtest 'compiled regexes are reused' => sub {
    my $elm = ELM->new(library => fixture_library());
    my $re = $elm->_compiled_regex('P..P');
    is $elm->_compiled_regex('P..P'), $re, 'same compiled regex returned';
    $elm->assign_all_elms('PKKP');
    is $elm->_compiled_regex('P..P'), $re, 'still cached after assignment';
};

subtest 'logic filter cache follows library updates' => sub {
    my $lib = fixture_library();
    my $elm = ELM->new(library => $lib, logic_filter => 1);
    my $hits = sub { [ map { $_->[3] } @{ $elm->assign_elm('TEST_PxxP', 'MPAAPKPLLPK') // [] } ] };
    is_deeply $hits->(), ['PLLP'], 'FP PAAP excluded';

    # Simulate `melm --update` bringing in new instance data
    my $elms = fixture_elms();
    $elms->{TEST_PxxP}{instances} = [ { logic => 'FP', seq => 'PLLP', organism => 'Homo sapiens' } ];
    $lib->elms($elms);
    is_deeply $hits->(), ['PAAP'], 'new FP list used after the library changes';
};

subtest 'class filters skip excluded classes' => sub {
    my $lib = fixture_library();
    my $elm = ELM->new(library => $lib, go_filter => '0005634', organism_filter => 'sapiens');
    is $elm->assign('TEST_PxxP', 'P..P', 'PKKP', undef, undef), undef, 'class without the GO term returns nothing';
    my $missing = fixture_elms();
    delete $_->{organism} for @{ $missing->{TEST_PxxP}{instances} };
    $lib->elms($missing);
    $elm = ELM->new(library => $lib, organism_filter => 'sapiens');
    my @warnings;
    local $SIG{__WARN__} = sub { push @warnings, @_ };
    is $elm->assign_elm('TEST_PxxP', 'PKKP'), undef, 'instances without organism data do not match';
    is_deeply \@warnings, [], 'and do not warn';
};

done_testing();
