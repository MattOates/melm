package ELM::Anchor v1.4.4;
=encoding UTF-8
=head1 NAME

ELM::Anchor - Class to wrap ANCHOR and get assignments

=head1 VERSION

Version v1.4.4

=cut

use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';

use File::Basename;
use IPC::Cmd qw(
    can_run
    run_forked
);

use Class::Tiny {
    #ANCHOR keeps its data files next to its binary unless told otherwise
    anchor_datapath => sub {
        my $anchor = can_run('anchor');
        return $anchor ? dirname($anchor) : undef;
    },
};

=head1 SYNOPSIS

This class is responsible for executing and parsing output from ANCHOR

To create an ELM::Anchor explicitly.

    use ELM::Anchor;

    my $anchor = ELM::Anchor->new();
    $anchor->assign($seq);
    ...

=head1 METHODS

=head1 ATTRIBUTES

=over 4

=item anchor_datapath

Directory holding ANCHOR's data files. Defaults to the directory containing
the C<anchor> binary on C<PATH>, or C<undef> if ANCHOR isn't installed.

=back

=head2 BUILD

Treat an explicit C<< anchor_datapath => undef >> (e.g. an unset command line
option) the same as not passing it, so the default is used.

=cut
sub BUILD($self, $args) {
    delete $self->{anchor_datapath} unless defined $self->{anchor_datapath};
}

=head2 check_anchor_installation

Die with a helpful message unless ANCHOR is installed and its data path
is an existing directory.

=cut
sub check_anchor_installation($self) {
    die "ANCHOR is not installed on this machine, you can get it from http://anchor.enzim.hu/\n"
        unless can_run('anchor');
    my $datapath = $self->anchor_datapath;
    die "ANCHOR data path " . ($datapath // '(none)') . " is not a directory, set it with --anchor-datapath\n"
        unless defined $datapath and -d $datapath;
}

=head2 assign

Get anchor morf and disorder assignments for a sequence

=cut
sub assign($self,$sequence) {

    #Run ANCHOR
    my $datapath = $self->anchor_datapath;
    die "No ANCHOR data path available, is ANCHOR installed?\n" unless defined $datapath;
    (my $quoted_path = $datapath) =~ s/'/'\\''/g;
    my $results = run_forked( "anchor -d '$quoted_path' -v /dev/stdin", { child_stdin => ">test\n$sequence\n", timeout => 600} );
    die "ANCHOR failed to run (exit code $results->{exit_code}): $results->{stderr}\n"
        if $results->{exit_code} or $results->{timeout};
    my @lines = split /\n/, $results->{stdout};

    #Return values
    my @iupred_probs = ();
    my @anchor_probs = ();
    my @anchor_ranges = ();

    #   Columns:
    #   1 - Amino acid number
    #   2 - One letter code
    #   3 - ANCHOR probability value
    #   4 - ANCHOR output
    #   5 - IUPred probability value
    #   6 - ANCHOR score 
    #   7 - S 
    #   8 - Eint 
    #   9 - Egain

    my $line = shift @lines;
    my $nextline;
    while ($line) {
        
        #Look a single line ahead to work out when we are at the end of a record
        $nextline = shift @lines;

        #If we are at the start of the file get the binding regions
        if ($line =~ /^# ANCHOR/) {
            #Then skip to the Predicted binding regions table
            while ($line !~ /^# Predicted binding regions/) { $line = $nextline; $nextline = shift @lines; }
            $line = $nextline;
            $nextline = shift @lines;
            #If we have some predicted binding sites add them to the list
            if ($line !~ /none/i) {
                while ($line !~ /^#$/) {
                    $line = $nextline;
                    $nextline = shift @lines;
                    last if $line =~ /^#$/;
                    $line =~ s/^#\s+//;
                    my (undef, $start, $end) = split /\s+/, $line;
                    push @anchor_ranges, [$start,$end];
                }
            }
        }

        #Ignore blank lines
        if ($line eq '') {
            $line = $nextline;
            next;
        }

        #If a line doesn't start with a hash assume it's model output
        if ($line !~ /^#/) {
            $line =~ s/^\s+//; #Trim any leading white space
            #Only bother to store the probability columns for this protein
            my (undef,undef,$anchor_prob,undef,$iupred_prob) = split /\s+/, $line;
            #Push these onto the list
            $anchor_prob =~ s/\s//g;
            $anchor_prob =~ s/0+$//g;
            $iupred_prob =~ s/\s//g;
            $iupred_prob =~ s/0+$//g;
            push @anchor_probs, $anchor_prob;
            push @iupred_probs, $iupred_prob;
        }

        $line = $nextline;
    }

    return (\@anchor_ranges,\@anchor_probs,\@iupred_probs);
}

=head1 AUTHOR

Matt Oates, C<< <mattoates at gmail.com> >>

=head1 BUGS

Please report any bugs or feature requests to C<mattoates@gmail.com>, or through
GitHub issues at L<https://github.com/MattOates/melm/issues>.


=head1 SUPPORT

You can find documentation for this module with the perldoc command.

    perldoc ELM::Anchor


You can also look for information at:

=over 4

=item * GitHub L<https://github.com/MattOates/melm>

=back


=head1 ACKNOWLEDGEMENTS

Please make sure to cite the original ELM authors when using mELM results:
    Holger Dinkel, Kim Van Roey, Sushama Michael, Norman E. Davey, 
    Robert J. Weatheritt, Diana Born, Tobias Speck, Daniel Krüger, 
    Gleb Grebnev, Marta Kubań, Marta Strumillo, Bora Uyar, 
    Aidan Budd, Brigitte Altenberg, Markus Seiler, Lucía B. Chemes,
    Juliana Glavina, Ignacio E. Sánchez, Francesca Diella, 
    and Toby J. Gibson (2014)
    The eukaryotic linear motif resource ELM: 10 years and counting
    Nucl. Acids Res. 42(D1): D259-D266 
    doi:10.1093/nar/gkt1047

If you have used mELM with ANCHOR predictions please cite the following:
    Bálint Mészáros, István Simon and Zsuzsanna Dosztányi (2009) 
    Prediction of Protein Binding Regions in Disordered Proteins
    PLoS Comput Biol 5(5): e1000376. 
    doi:10.1371/journal.pcbi.1000376

=head1 LICENSE AND COPYRIGHT

Copyright 2014-2026 Matt Oates.

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.


=cut

1;