package ELM v1.4.4;
=encoding UTF-8
=head1 NAME

ELM - Class to do analysis with the ELM regex library

=head1 VERSION

Version v1.4.4

=cut

use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';

use ELM::Library;
use ELM::Utils;
use ELM::Anchor;
use ELM::AminoAcids 'score';
use ELM::Calc qw(runencode any_overlap);

use Class::Tiny qw(
    type
    max_class_expect
    min_elm_complexity
    max_elm_probability
    morf_filter
    disorder_filter
    logic_filter
    go_filter
    organism_filter), {
    num_elms_threshold => sub { 1 },
    #Downloads the ELM library on first use if there is no local copy
    library            => sub { ELM::Library->new->fetch_if_missing },
    anchor             => sub { ELM::Anchor->new },
    #Internal caches, not constructor arguments
    _regex_cache       => sub { {} },
    _logic_cache       => sub { {} },
};

=head1 SYNOPSIS

This class is responsible for all high level analysis that can be performed with ELM

    use ELM;

    my $elm = ELM->new();
    ...

=head1 ATTRIBUTES

All optional, passed to C<new>. Unset filters are not applied.

=over 4

=item library

An L<ELM::Library>. Defaults to the local library, downloading it from
elm.eu.org on first use if there isn't one.

=item anchor

An L<ELM::Anchor>, used by the MoRF and disorder filters.

=item type

Only assign ELM classes of this type: CLV, DEG, DOC, LIG, MOD or TRG.

=item max_class_expect

Skip ELM classes whose annotated probability is at or above this.

=item min_elm_complexity / max_elm_probability

Drop matches whose entropy rate is below, or whose probability is above,
these limits.

=item logic_filter

Drop matches identical to a known false positive instance of the class.

=item morf_filter / disorder_filter

Only keep matches overlapping an ANCHOR predicted binding (MoRF) region, or
an IUPred disordered region. Requires ANCHOR.

=item go_filter

Only use classes annotated with this GO term ID (digits, without C<GO:>).

=item organism_filter

Only use classes with a true positive instance in an organism whose name
contains this text (case insensitive).

=item num_elms_threshold

Number of overlapping ELMs a residue needs to count as motif rich when
masking. Defaults to 1.

=back

=head1 METHODS

=head2 assign_elm

Assign a single ELM class to a given sequence string. If MoRF or disorder
filtering is turned on, precomputed regions (from L</predict_regions>) can be
passed in to avoid running ANCHOR again; otherwise they are computed here.

=cut
sub assign_elm($self, $elm, $seq, $morf_regions = undef, $dis_regions = undef) {
    if (($self->morf_filter or $self->disorder_filter) and not ($morf_regions and $dis_regions)) {
        ($morf_regions, $dis_regions) = $self->predict_regions($seq);
    }

    return $self->assign($elm, $self->library->elms->{$elm}{regex}, $seq, $morf_regions, $dis_regions);
}

=head2 predict_regions

Run ANCHOR once over a sequence string and return a pair of arrayrefs:
the predicted MoRF (binding) regions and the IUPred disordered regions,
each as a list of [start,end] pairs.

=cut
sub predict_regions($self, $seq) {
    my ($morf_regions, undef, $iupred) = $self->anchor->assign($seq);
    my $dis_regions = runencode($iupred) // [];
    return ($morf_regions, $dis_regions);
}

=head2 assign_all_elms

Assign all ELM classes given filter options to a sequence string

=cut
sub assign_all_elms($self, $seq) {

    #Run ANCHOR once per sequence rather than once per ELM class
    my ($morf_regions, $dis_regions);
    if ($self->morf_filter or $self->disorder_filter) {
        ($morf_regions, $dis_regions) = $self->predict_regions($seq);
    }

    my $elms = $self->library->elms;
    my @assignment;
    foreach my $elm (keys %$elms) {

        #Ignore those ELM classes that are below the user defined probability threshold
        if ($self->max_class_expect) {
            next if $elms->{$elm}{probability} >= $self->max_class_expect;
        }

        #Ignore all the ELM classes but the type requested
        if ($self->type) {
            next if $elms->{$elm}{type} ne $self->type;
        }

        push @assignment, $self->assign_elm($elm, $seq, $morf_regions, $dis_regions);
    }

    return @assignment;
}

=head2 assign

Take a regular expression and return all of the ([start,end,substr]...) matched results.
Matches may overlap, every start position in the sequence is tried.

=cut
sub assign($self, $elm_name, $regex, $string, $morf_regions, $dis_regions) {

    #Class level filters only depend on the ELM class, so check them once
    #up front and skip scanning the sequence entirely if the class is excluded
    if ($self->go_filter and $self->library->go_terms_version) {
        return unless $self->_go_filter_ok($elm_name);
    }
    if ($self->organism_filter) {
        return unless $self->_organism_filter_ok($elm_name);
    }

    #Hoist per match options out of the loop to avoid repeated accessor calls
    my $excluded_seqs   = $self->logic_filter ? $self->_logic_excluded_seqs($elm_name) : undef;
    my $max_probability = $self->max_elm_probability;
    my $min_complexity  = $self->min_elm_complexity;
    my $morf_filter     = $self->morf_filter;
    my $disorder_filter = $self->disorder_filter;
    my $matcher         = $self->_compiled_regex($regex);

    my @ret;
    my ($start,$end,$seq,$prob,$entropy,$entrorate);
    #Zero width lookahead so that overlapping motif instances are all found
    while ($string =~ /$matcher/g) {
        ($start,$end,$seq) = ($-[1]+1, $+[1], $1);
        next if $end < $start; #Ignore empty matches
        if ($excluded_seqs) {
            next if exists $excluded_seqs->{$seq};
        }
        ($prob, $entropy, $entrorate) = score($seq);
        if ($max_probability) {
            next if $prob > $max_probability;
        }
        if ($min_complexity) {
            next if $entrorate < $min_complexity;
        }
        if ($morf_filter) {
            next unless any_overlap($start,$end,$morf_regions);
        }
        if ($disorder_filter) {
            next unless any_overlap($start,$end,$dis_regions);
        }
        push @ret, [$elm_name, $start, $end, $seq, $prob, $entropy, $entrorate];
    }
    if (@ret < 1) {
        return;
    } else {
        return \@ret;
    }
}

=head2 collapse_assignment

Collapse multiple assignments into a single list of disjoint ([start,end]...) and per residue counts of collapsed data

=cut
sub collapse_assignment($self,$sequence,$assignments,%opt) {

    #Create a list of assignment counts per residue
    my @ass = (0) x length $sequence;
    foreach my $motif (map {@$_} @$assignments) {
        $ass[$_-1]++ for $motif->[1]..$motif->[2];
    }

    #Flag residues that reach the threshold number of ELMs, then optionally invert
    #so that everything below the threshold is flagged instead.
    #With a threshold of 1 [5,3,2,1,1,1,2,0,0,3] inverts to [0,0,0,0,0,0,0,1,1,0]
    my $threshold = $self->num_elms_threshold // 1;
    @ass = map { $_ >= $threshold ? 1 : 0 } @ass;
    if ($opt{invert}) {
        $_ = 1 - $_ for @ass;
    }

    #Runlength encode the assignment flags to get paired assignments again
    return runencode(\@ass, threshold => 1);
}

=head2 mask

Mask a string hard/soft based on a list of start,end pairs [[start,end],...]

=cut
sub mask($self,$sequence,$assignments,%opt) {
    foreach my $assignment (@$assignments) {
        if ($opt{hard_mask}) {
            substr($sequence,$assignment->[0]-1,1+$assignment->[1]-$assignment->[0]) = 'x' x (1+$assignment->[1]-$assignment->[0]);  
        } else {
            substr($sequence,$assignment->[0]-1,1+$assignment->[1]-$assignment->[0]) = lc substr($sequence,$assignment->[0]-1,1+$assignment->[1]-$assignment->[0]);  
        }
    }
    $sequence;
}

#Compile each ELM regex once, wrapped in a zero width lookahead so overlapping matches are found
sub _compiled_regex($self, $regex) {
    return $self->_regex_cache->{$regex} //= qr/(?=($regex))/;
}

#Set of instance sequences with the given logic (default FP) for an ELM class.
#Cached per class, and rebuilt if the library's instance data is replaced.
sub _logic_excluded_seqs($self, $elm_name, $logic = 'FP') {
    my $instances = $self->library->elms->{$elm_name}{instances} // [];
    my $cached = $self->_logic_cache->{$logic}{$elm_name};
    return $cached->{seqs} if $cached and $cached->{instances} == $instances;
    my %seqs = map { $_->{seq} => undef }
               grep { defined $_->{logic} and $_->{logic} eq $logic and defined $_->{seq} } @$instances;
    $self->_logic_cache->{$logic}{$elm_name} = { instances => $instances, seqs => \%seqs };
    return \%seqs;
}

sub _logic_filter_ok($self, $elm_name, $seq, %opt) {
    return exists $self->_logic_excluded_seqs($elm_name, $opt{logic} // 'FP')->{$seq} ? 0 : 1;
}

sub _go_filter_ok($self, $elm_name) {
    my $go_filter = $self->go_filter;
    my $go_terms = $self->library->elms->{$elm_name}{go_terms} // [];
    return 0 != grep { defined $_->{go_id} and $_->{go_id} eq $go_filter } @$go_terms;
}

sub _organism_filter_ok($self, $elm_name) {
    # At least one true positive (TP) example from a substr match to the organism text must exist
    my $organism = fc $self->organism_filter;
    my $instances = $self->library->elms->{$elm_name}{instances} // [];
    return 0 != grep { defined $_->{logic} and $_->{logic} eq 'TP'
                       and defined $_->{organism} and index(fc $_->{organism}, $organism) != -1 } @$instances;
}

=head1 AUTHOR

Matt Oates, C<< <mattoates at gmail.com> >>

=head1 BUGS

Please report any bugs or feature requests to C<mattoates@gmail.com>, or through
GitHub issues at L<https://github.com/MattOates/melm/issues>.


=head1 SUPPORT

You can find documentation for this module with the perldoc command.

    perldoc ELM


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
