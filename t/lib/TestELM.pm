package TestELM;
# Test helpers: a tiny, fully controlled ELM library and a fake ANCHOR binary.
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use File::Temp qw(tempdir);
use File::Spec;
use JSON::PP ();
use Exporter 'import';

our @EXPORT_OK = qw(fixture_elms write_fixture_library fixture_library fake_anchor);

sub fixture_elms {
    return {
        TEST_PxxP => {
            accession   => 'ELME000001',
            elm_name    => 'TEST_PxxP',
            type        => 'LIG',
            description => 'Proline rich test motif',
            regex       => 'P..P',
            probability => '0.001',
            instances   => [
                { accession => 'ELMI000001', id => 'P00001', start => 2, end => 5, logic => 'FP', seq => 'PAAP', organism => 'Mus musculus' },
                { accession => 'ELMI000002', id => 'P00002', start => 7, end => 10, logic => 'TP', seq => 'PLLP', organism => 'Homo sapiens' },
            ],
        },
        TEST_KK => {
            accession   => 'ELME000002',
            elm_name    => 'TEST_KK',
            type        => 'MOD',
            description => 'Di-lysine test motif',
            regex       => 'KK',
            probability => '0.002',
            go_terms    => [ { go_id => '0005634', go_term => 'nucleus' } ],
        },
    };
}

# Write a fixture library cache file in the same JSON format ELM::Library uses
sub write_fixture_library($dir, $elms = fixture_elms()) {
    my $path = File::Spec->catfile($dir, '.elm.json');
    open my $fh, '>', $path or die "Could not write $path: $!";
    print $fh JSON::PP->new->canonical->ascii->pretty->encode({
        format => 'melm-elm-library', format_version => 1,
        classes_version => '1.4', instances_version => '1.4', go_terms_version => '1.4',
        elms => $elms,
    });
    close $fh;
    return $path;
}

sub fixture_library($elms = fixture_elms()) {
    require ELM::Library;
    my $dir = tempdir(CLEANUP => 1);
    return ELM::Library->new(elm_lib_path => write_fixture_library($dir, $elms));
}

# Create a fake `anchor` executable in a temp dir. It checks it was given a real
# -d datapath, logs each invocation, reports MoRF region $morf ([start,end]) and
# IUPred disorder of 0.9 inside $dis ([start,end]) and 0.1 elsewhere.
sub fake_anchor(%opt) {
    my $dir = tempdir(CLEANUP => 1);
    my $log = File::Spec->catfile($dir, 'calls.log');
    my ($ms, $me) = @{ $opt{morf} // [3, 6] };
    my ($ds, $de) = @{ $opt{dis} // [1, 10] };
    my $script = File::Spec->catfile($dir, 'anchor');
    open my $fh, '>', $script or die $!;
    print $fh <<"SCRIPT";
#!$^X
use strict; use warnings;
my \%args = \@ARGV;
die "bad datapath\\n" unless defined \$args{'-d'} and -d \$args{'-d'};
open my \$log, '>>', '$log' or die; print \$log "call\\n"; close \$log;
my \$seq = join '', grep { !/^>/ } <STDIN>; \$seq =~ s/\\s//g;
print "# ANCHOR fake\\n# Predicted binding regions\\n#\\tNr.\\tStart\\tEnd\\tLength\\n";
print "#\\t1\\t$ms\\t$me\\t", $me - $ms + 1, "\\n#\\n# Columns:\\n";
my \$i = 0;
for my \$aa (split //, \$seq) {
    \$i++;
    my \$dis = (\$i >= $ds and \$i <= $de) ? '0.9000' : '0.1000';
    print "   \$i \$aa 0.5000 0 \$dis 0 0 0 0\\n";
}
SCRIPT
    close $fh;
    chmod 0755, $script;
    return ($dir, $log);
}

1;
