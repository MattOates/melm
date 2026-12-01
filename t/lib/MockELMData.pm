package MockELMData;
# Canned elm.eu.org responses, keyed by URL path. Shared by MockELMServer
# (tests) and dev/exercise-melm.sh (a static mock site served over HTTP).
use v5.20.0;
use strict;
use warnings;
use utf8;

my $T = "\t";
sub row { join($T, map { qq{"$_"} } @_) . "\n" }

our %RESPONSES = (
    'elms/elms_index.tsv' =>
        "#ELM_Classes_Download_Version: 1.4\n"
        . "#ELM_Classes_Download_Date: 2026-11-30\n"
        . row(qw(Accession ELMIdentifier FunctionalSiteName Description Regex Probability), '#Instances', '#Instances_in_PDB')
        . row('ELME000001', 'TEST_PxxP', 'Proline test site', 'Recognised by β-propeller domains (Krüger)', 'P..P', '0.001', '2', '0')
        . row('ELME000002', 'TEST_KK', 'Lysine test site', 'Di-lysine', 'KK', '0.002', '0', '0'),
    'instances.tsv' =>
        "#ELM_Instance_Download_Version: 1.4\r\n"
        . row(qw(Accession ELMType ELMIdentifier ProteinName Primary_Acc Accessions Start End References Methods InstanceLogic PDB Organism)) =~ s/\n/\r\n/r
        . row('ELMI000001', 'LIG', 'TEST_PxxP', 'A_MOUSE', 'P00001', 'P00001', '2', '5', '1', 'x', 'false positive', '', 'Mus musculus') =~ s/\n/\r\n/r
        . row('ELMI000002', 'LIG', 'TEST_PxxP', 'B_HUMAN', 'P00002', 'P00002', '7', '10', '1', 'x', 'true positive', '', 'Homo sapiens') =~ s/\n/\r\n/r,
    'instances.fasta' =>
        ">sp|P00001|A_MOUSE\nMPAAPKG\n>sp|P00002|B_HUMAN\nMKKKKKPLLPKK\n",
    'goterms.tsv' =>
        "#ELM_GOTERMs_Download_Version: 1.4\n"
        . row(qw(ELM_identifier GO_ID GO_term))
        . row('TEST_KK', 'GO:0005634', 'nucleus'),
);

1;
