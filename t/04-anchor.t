#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";

use ELM;
use ELM::Anchor;
use TestELM qw(fixture_library fake_anchor);

my $lib = fixture_library();

subtest 'missing ANCHOR is reported cleanly' => sub {
    local $ENV{PATH} = '/nonexistent';
    my $anchor = ELM::Anchor->new;
    is $anchor->anchor_datapath, undef, 'datapath getter works without arguments';
    eval { $anchor->check_anchor_installation };
    like $@, qr/ANCHOR is not installed/, 'check_anchor_installation dies helpfully';
};

my ($dir, $log) = fake_anchor(morf => [3, 6], dis => [1, 10]);
local $ENV{PATH} = "$dir:$ENV{PATH}";

subtest 'datapath' => sub {
    is(ELM::Anchor->new->anchor_datapath, $dir, 'defaults to the anchor install dir');
    is(ELM::Anchor->new(anchor_datapath => undef)->anchor_datapath, $dir, 'explicit undef falls back to default');
    is(ELM::Anchor->new(anchor_datapath => '/tmp')->anchor_datapath, '/tmp', 'explicit path is kept');
    ok eval { ELM::Anchor->new->check_anchor_installation; 1 }, 'installation check passes';
    eval { ELM::Anchor->new(anchor_datapath => '/nonexistent/anchor')->check_anchor_installation };
    like $@, qr{ANCHOR data path /nonexistent/anchor is not a directory}, 'bad datapath reported';
};

subtest 'ANCHOR output is parsed' => sub {
    my ($morf, $anchor, $iupred) = ELM::Anchor->new->assign('PKKPAAPKKPAAPKKP');
    is_deeply $morf, [[3, 6]], 'binding regions';
    is scalar @$iupred, 16, 'one IUPred value per residue';
};

# Motifs: P..P at 1-4, 4-7, 7-10, 10-13 and 13-16 (TEST_PxxP), KK at 2-3, 8-9 and 14-15 (TEST_KK)
my $seq = 'PKKPAAPKKPAAPKKP';

subtest 'disorder filter' => sub {
    unlink $log;
    my $elm = ELM->new(library => $lib, disorder_filter => 1);
    my @ass = $elm->assign_all_elms($seq);
    my @starts = sort { $a <=> $b } map { $_->[1] } map {@$_} @ass;
    is_deeply \@starts, [1, 2, 4, 7, 8, 10], 'only motifs overlapping disordered residues 1-10';
    open my $fh, '<', $log or die $!;
    my @calls = <$fh>;
    is scalar @calls, 1, 'ANCHOR run once per sequence, not once per ELM class';
};

subtest 'MoRF filter' => sub {
    my $elm = ELM->new(library => $lib, morf_filter => 1);
    my @ass = $elm->assign_all_elms($seq);
    my @starts = sort { $a <=> $b } map { $_->[1] } map {@$_} @ass;
    is_deeply \@starts, [1, 2, 4], 'only motifs overlapping the binding region 3-6';
};

done_testing();
