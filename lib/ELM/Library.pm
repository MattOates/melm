package ELM::Library v1.4.4;
=encoding UTF-8
=head1 NAME

ELM::Library - Class to hold the ELM regex library

=head1 VERSION

Version v1.4.4

=cut

use v5.20.0;
use strict;
use warnings;
use autodie;
no warnings 'experimental::signatures';
use feature 'signatures';

use ELM::Utils qw(get_www replace_file);

use Cwd qw/abs_path/;
use JSON::PP ();
use Safe;

#Identifies the cache file format, bump format_version if the layout changes
use constant CACHE_FORMAT         => 'melm-elm-library';
use constant CACHE_FORMAT_VERSION => 1;

use Class::Tiny qw(
    elms
    go_terms_version
    classes_version
    instances_version
    updated),{
    elm_lib_path    => sub { $ENV{HOME} . '/.elm.json' },
    #Pre JSON cache location, converted automatically on first use
    legacy_lib_path => sub { $ENV{HOME} . '/.elm.dat' },
    #Where to download ELM data from, MELM_ELM_URL overrides it (mirrors, testing)
    #Plain HTTP on purpose: elm.eu.org's TLS certificate expired in 2021, so HTTPS
    #fails verification. Switch the default back to https once ELM renews it.
    elm_base_url    => sub { ($ENV{MELM_ELM_URL} // 'http://elm.eu.org') =~ s{/+\z}{}r },
};

=head1 SYNOPSIS

This class is responsible for all high level operations on creating and maintaining a local ELM library.
Data is automatically downloaded from elm.eu.org and can be updated programatically.

To create an ELM::Library explicitly.

    use ELM::Library;

    my $lib = ELM::Library->new();
    ...

=head1 METHODS

=head1 ATTRIBUTES

These can be passed to C<new>:

=over 4

=item elm_lib_path

Path of the JSON library cache, F<~/.elm.json> by default.

=item legacy_lib_path

Path of a pre-JSON F<.elm.dat> cache to convert if there is no JSON cache,
F<~/.elm.dat> by default. Pass C<undef> to disable conversion.

=item elm_base_url

Base URL that ELM data is downloaded from. Defaults to the
C<MELM_ELM_URL> environment variable if set, otherwise
C<http://elm.eu.org>. Useful for a local mirror or for testing.

=back

These are read only, populated from the cache or by L</update>:
C<elms> (the classes keyed by ELM identifier), C<classes_version>,
C<instances_version>, C<go_terms_version>, and C<updated> (true once this
object has downloaded the library).

=head2 BUILD

Load the local ELM library, if there is one, when the object is created.
Construction never touches the network: call L</fetch_if_missing> or
L</update> to download.

=cut
sub BUILD($self, $args) {
    $self->load_elm_classes;
}

=head2 exists

Check to see if the library cache file exists

=cut
sub exists($self) {
    return -e $self->elm_lib_path;
}

=head2 is_loaded

True if library data has been loaded from disk or downloaded

=cut
sub is_loaded($self) {
    return defined $self->classes_version;
}

=head2 fetch_if_missing

Download the library from elm.eu.org if none could be loaded from disk.
Returns the library, so it can be chained after C<new>.

=cut
sub fetch_if_missing($self) {
    unless ($self->is_loaded) {
        say STDERR "Could not find an ELM library at " . $self->elm_lib_path . " so fetching a fresh one for the first time";
        $self->update;
    }
    return $self;
}

=head2 load_elm_classes

Load the cached ELM classes/instances data from the JSON cache at
C<elm_lib_path> (F<~/.elm.json> by default). If there is no JSON cache but
an older melm F<~/.elm.dat> cache exists it is converted to JSON. If there
is neither, nothing is loaded and L</is_loaded> is false.

=cut
sub load_elm_classes($self) {
    if ($self->exists) {
        $self->_set_from_cache($self->_read_cache($self->elm_lib_path), $self->elm_lib_path);
    } elsif (defined $self->legacy_lib_path and -e $self->legacy_lib_path) {
        my $legacy = $self->legacy_lib_path;
        say STDERR "Converting the ELM library cache at $legacy to JSON at " . $self->elm_lib_path;
        $self->_set_from_cache($self->_read_cache($legacy), $legacy);
        $self->_write_cache();
        say STDERR "Done, $legacy is no longer used and can be deleted";
    } else {
        return;
    }
    say STDERR "Local ELM cache has no GO term data, run `melm --update` to fetch it"
        unless $self->go_terms_version;
}

#JSON codec for the cache: the XS module is ~50x faster to load a full
#library, JSON::PP (core Perl) is the fallback. Output is sorted and ASCII
#only so it is stable to diff and safe whatever the descriptions contain.
sub _json {
    state $class = eval { require Cpanel::JSON::XS; 'Cpanel::JSON::XS' } // 'JSON::PP';
    return $class->new->canonical->ascii->pretty;
}

#Read a cache file and return its contents as a hashref. Handles the JSON
#format and, for converting old caches, the Data::Dumper format older melm
#versions wrote. That is evaluated in a Safe compartment so it can only
#build data structures, not run arbitrary code.
sub _read_cache($self, $path) {
    open my $fh, '<:raw', $path or die "Could not read ELM library $path: $!\n";
    my $text = do { local $/; <$fh> };
    close $fh;

    my $data;
    if ($text =~ /\A\s*\{/) {
        $data = eval { _json()->decode($text) };
    } else {
        my $legacy = Safe->new->reval($text);
        $data = { classes_version => $legacy->[0], instances_version => $legacy->[1],
                  elms => $legacy->[2], go_terms_version => $legacy->[3] }
            if ref $legacy eq 'ARRAY';
    }
    die "The ELM library at $path is unreadable or corrupt, delete it and run `melm --update`\n"
        unless ref $data eq 'HASH' and ref $data->{elms} eq 'HASH';
    die "The ELM library at $path was written by a newer melm, run `melm --update` or upgrade melm\n"
        if ($data->{format_version} // 0) > CACHE_FORMAT_VERSION;
    return $data;
}

sub _set_from_cache($self, $data, $path) {
    $self->elms($data->{elms});
    $self->classes_version($data->{classes_version});
    $self->instances_version($data->{instances_version});
    $self->go_terms_version($data->{go_terms_version});
}

#Atomically write the library to elm_lib_path as JSON
sub _write_cache($self) {
    my $json = _json()->encode({
        format            => CACHE_FORMAT,
        format_version    => CACHE_FORMAT_VERSION,
        classes_version   => $self->classes_version,
        instances_version => $self->instances_version,
        go_terms_version  => $self->go_terms_version,
        elms              => $self->elms,
    });
    replace_file($self->elm_lib_path, $json);
    my $backup = $self->elm_lib_path . '.bak';
    unlink $backup if -e $backup;
}

=head2 update

Update the ELM definitions from elm.eu.org. The library is only downloaded
once per process: if it has already been fetched (for example automatically
because there was no local cache) calling this again does nothing unless
C<< force => 1 >> is given. The JSON cache file is replaced atomically, so a
failed download never leaves a truncated library behind.

=cut
sub update($self, %opt) {
    return if $self->updated and not $opt{force};
    say STDERR "Updating ELM classes file " . $self->elm_lib_path;
    $self->_update_elm_classes();
    $self->_update_elm_instances();
    $self->_update_go_terms();
    $self->_write_cache();
    $self->updated(1);
}

=head2 list_classes

Print out all of the ELM classes in a simple TSV format

=cut
sub list_classes($self) {
    my %elms = %{ $self->elms };
    say "#Cached melm data for version " . $self->classes_version . " of the ELM classes library";
    say "#" . join "\t", 'Accession', 'Type', 'Name', 'Description', 'Regex', 'Expectation';
    foreach my $elm (keys %elms) {
        say "$elms{$elm}{accession}\t$elms{$elm}{type}\t$elm\t$elms{$elm}{description}\t$elms{$elm}{regex}\t$elms{$elm}{probability}";
    }
}

=head2 list_instances

Print out all of the ELM instances in a simple TSV format

=cut
sub list_instances($self) {
    my %elms = %{ $self->elms };
    say "#Cached melm data for version " . $self->instances_version . " of the ELM instances library";
    say "#" . join "\t", 'Accession', 'Name', 'Primary UniProt Accession', 'Start', 'End', 'Sequence', 'Assignment Logic';
    foreach my $elm (keys %elms) {
        foreach my $instance (@{$elms{$elm}{instances}}) {
            say "$instance->{accession}\t$elm\t$instance->{id}\t$instance->{start}\t$instance->{end}\t$instance->{seq}\t$instance->{logic}";
        }
    }
}

#Refresh the cached ELM classes file and populate %elms with latest data
sub _update_elm_classes($self) {
    my $classes_version;
    $self->elms({}); #Wipe out existing elms
    my $class_tsv = get_www($self->elm_base_url . '/elms/elms_index.tsv');
    #Each record looks like:
    #Pre 1.4
    #Accession  ELMIdentifier   Description Regex   Probability #Instances  #Instances_in_PDB
    #Post 1.4
    #Accession ELMIdentifier FunctionalSiteName Description Regex Probability #Instances #Instances_in_PDB
    #ELME000080"    "TRG_PEX_1" "Wxxx[FY] motifs present in N-terminal half of Pex5 bind to Pex13 and Pex14 at peroxisomal and glycosomal membranes to facilitate entrance of PTS1 cargo proteins into the organellar lumen. =>"W...[FY] =>"0.000222625 =>"27"  "1"
    foreach my $record (split /\n/, $class_tsv) {
        $record =~ s/\r//g;
        (undef,$classes_version) = split /: /, $record if ($record =~ /^#ELM_Classes_Download_Version/);
        next if $record =~ /^(#|"Accession)/; #Ignore the header
        $record =~ s/"//g;
        my ($elm_id,$elm_name,$name,$description,$regex,$probability,$instances,$instances_in_pdb) = split /\t/, $record;
        my ($type) = split /_/, $elm_name;
        $self->elms->{$elm_name} = {accession => $elm_id, elm_name => $elm_name, site => $name, type => $type, description => $description, regex => $regex, probability => $probability};
    }
    $self->classes_version($classes_version);
    say STDERR "Updated ELM library to version $classes_version";
}

#Get the sequence for an instance from ELM
sub _get_instance_seqs($self) {
    say STDERR "Downloading instance protein sequences from ELM.";
    my $fasta = get_www($self->elm_base_url . '/instances.fasta?q=*');
    my %sequences;
    #Hard assumption, ELM gives out sequences as a single line (appears true)
    foreach my $record (split />/, $fasta) {
        next if $record =~ /^\s*$/;
        my ($id,$seq) = split /\n/, $record;
        my (undef, $up_id) = split /\|/, $id;
        $sequences{$up_id} = $seq;
    }
    return %sequences;
}

#Refresh the cached ELM instances data
sub _update_elm_instances($self) {
    my $instances_version;
    my %instance_logic = ('false positive' => 'FP','true negative' => 'TN','true positive', => 'TP', 'unknown' => 'U');
    my $instances_tsv = get_www($self->elm_base_url . '/instances.tsv?q=*');
    my %uniprot_sequences = $self->_get_instance_seqs();
    #Each record looks like:
    #Accession, ELMType, ELMIdentifier, ProteinName, Primary_Acc, Accessions, Start, End, References, Methods, InstanceLogic, PDB, Organism
    #"ELMI000471"   "LIG"   "LIG_SH2_SRC"   "SRC_HUMAN" "P12931"    "P12931 E1P5V4 Q76P87 Q86VB9 Q9H5A8"    "530"   "533"   "10360179"  "x-ray crystallography" "true positive" ""  "Homo sapiens"
    foreach my $record (split /\n/, $instances_tsv) {
        $record =~ s/\r//g;
        (undef, $instances_version) = split /: /, $record if ($record =~ /^#ELM_Instance_Download_Version/);
        next if $record =~ /^(#|"Accession)/; #Ignore the header
        $record =~ s/"//g;
        my ($elm_id, $type, $elm_name, $protein_name, $up_id, $alt_up_id, $start, $end, $references, $methods, $logic, $pdb, $organism) = split /\t/, $record;
        my $seq = substr( $uniprot_sequences{$up_id}, $start-1, 1+$end-$start );
        push @{$self->elms->{$elm_name}{instances}}, {accession => $elm_id, id => $up_id, start => $start, end => $end, logic => $instance_logic{$logic}, seq => $seq, organism => $organism};
    }
    say STDERR "Instances data updated to version $instances_version.";
    $self->instances_version($instances_version);
}

#Refresh the cached GO term data
sub _update_go_terms($self) {
    my $go_terms_version;
    my $go_term_tsv = get_www($self->elm_base_url . '/goterms.tsv');

    foreach my $record (split /\n/, $go_term_tsv) {
        $record =~ s/\r//g;
        (undef, $go_terms_version) = split /: /, $record if ($record =~ /^#ELM_GOTERMs_Download_Version/);
        next if $record =~ /^(#|"ELM)/; #Ignore the header
        $record =~ s/"//g;
        my ($elm_name, $go_id, $go_term) = split /\t/, $record;
        $go_id =~ s/^GO://;
        push @{$self->elms->{$elm_name}{go_terms}}, {go_id => $go_id, go_term => $go_term};
    }
    say STDERR "GO data updated to version $go_terms_version.";
    $self->go_terms_version($go_terms_version);
}

=head1 AUTHOR

Matt Oates, C<< <mattoates at gmail.com> >>

=head1 BUGS

Please report any bugs or feature requests to C<mattoates@gmail.com>, or through
GitHub issues at L<https://github.com/MattOates/melm/issues>.


=head1 SUPPORT

You can find documentation for this module with the perldoc command.

    perldoc ELM::Library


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