#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use Test::More;
use File::Temp qw(tempdir);
use File::Spec;
use FindBin;
use lib "$FindBin::Bin/lib";
use TestELM qw(write_fixture_library fake_anchor);

plan skip_all => 'Bio::SeqIO required for CLI tests' unless eval { require Bio::SeqIO; 1 };

my $root = File::Spec->catdir($FindBin::Bin, '..');
my $melm = File::Spec->catfile($root, 'bin', 'melm');
my $libdir = File::Spec->catdir($root, 'lib');

my $home = tempdir(CLEANUP => 1);
write_fixture_library($home);
local $ENV{HOME} = $home;

my $fasta = File::Spec->catfile($home, 'test.fa');
open my $fh, '>', $fasta or die $!;
print $fh ">seq1\nMPAAPKPLLPKKA\n";
close $fh;

sub melm(@args) {
    my $cmd = join ' ', map { "'$_'" } $^X, "-I$libdir", $melm, @args;
    my $out = `$cmd 2>/dev/null`;
    return ($out, $? >> 8);
}

sub assigned($out) { [ sort map { (split /\t/)[1] } grep { !/^seqid/ } split /\n/, $out ] }

subtest '-o is the organism filter and -g the GO filter' => sub {
    my ($out) = melm('--assign', '-o', 'sapiens', $fasta);
    is_deeply assigned($out), [qw(TEST_PxxP TEST_PxxP)], '-o sapiens keeps classes with human TP instances';
    ($out) = melm('--assign', '-g', '0005634', $fasta);
    is_deeply assigned($out), [qw(TEST_KK)], '-g filters on GO term';
};

subtest 'short flags are case sensitive' => sub {
    # -M (MoRF filter) must not be read as -m (mask motifs), nor -C as -c (list classes)
    my ($out) = melm('-m', $fasta);
    like $out, qr/^MpaapKpllpkkA$/m, '-m masks motif regions';
    ($out) = melm('-C', '0', $fasta);
    unlike $out, qr/^#Cached/m, '-C is min complexity, not --list-classes';
    like $out, qr/^>seq1/m, 'sequences still output';
};

subtest 'GFF3 output' => sub {
    my ($out) = melm('--assign', '--GFF3', '--type=MOD', $fasta);
    like $out, qr/^##gff-version 3$/m, 'GFF header';
    like $out, qr/\tID=1;Name=TEST_KK;Alias=ELME000002$/m, 'Alias holds the ELM accession';
    unlike $out, qr/HASH\(/, 'no stringified objects';
};

subtest 'list headers' => sub {
    my ($out) = melm('--list-classes');
    like $out, qr/^#Cached melm data for version 1\.4 of the ELM classes library$/m, 'classes header';
    ($out) = melm('--list-instances');
    like $out, qr/^#Cached melm data for version 1\.4 of the ELM instances library$/m, 'instances header';
};

subtest 'num-elms masking' => sub {
    # PxxP at 2-5 and 7-10, KK at 11-12: nothing has two ELMs so everything is masked
    my ($out) = melm('--num-elms=2', $fasta);
    like $out, qr/^mpaapkpllpkka$/m, 'all residues below threshold soft masked';
    ($out) = melm('--num-elms=1', $fasta);
    like $out, qr/^mPAAPkPLLPKKa$/m, 'only motif free residues masked';
};

subtest 'disorder filter with ANCHOR' => sub {
    my ($dir) = fake_anchor(dis => [1, 6]);
    local $ENV{PATH} = "$dir:$ENV{PATH}";
    my ($out, $exit) = melm('--assign', '-D', $fasta);
    is $exit, 0, 'runs successfully';
    is_deeply assigned($out), [qw(TEST_PxxP)], 'only motifs in disordered region';
};

done_testing();
