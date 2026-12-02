package ELM::Utils v1.4.4;
require Exporter;
=encoding UTF-8
=head1 NAME

ELM::Utils - Common helper functions

=head1 VERSION

Version v1.4.4

=cut

use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';

our @ISA = qw(Exporter);
our @EXPORT_OK = qw(get_www replace_file);

use File::Copy qw(copy);

use HTTP::Tiny;
use Encode ();

=head1 SYNOPSIS

This module exports common helper functions

=head1 FUNCTIONS

=head2 get_www

Fetch a URL and return its body as decoded text, dying on failure.
Uses HTTP::Tiny, which ships with Perl, so downloading needs no extra
modules (and the single-file release needs no bundled HTTP stack).
HTTPS additionally needs IO::Socket::SSL and Net::SSLeay.

=cut
sub get_www($url) {
    if ($url =~ /^https:/i and not eval { require IO::Socket::SSL; require Net::SSLeay; 1 }) {
        say STDERR "Sorry $url requires HTTPS support and your Perl does not have IO::Socket::SSL and Net::SSLeay installed.";
        say STDERR 'Try `cpanm IO::Socket::SSL` to install them.';
        exit 1;
    }
    my $http = HTTP::Tiny->new(
        timeout => 600, # Wait up to 10 minutes, ELM can be very slow to respond
        agent   => "melm/$ELM::Utils::VERSION ",
    );
    my $response = $http->get($url);
    unless ($response->{success}) {
        my $detail = $response->{status} == 599 ? ": $response->{content}" : '';
        $detail =~ s/\s+\z//;
        die "Failed whilst contacting $url: $response->{status} $response->{reason}$detail\n"
          . "If ELM can't be reached, download https://raw.githubusercontent.com/MattOates/melm/master/.elm.json and save it as ~/.elm.json\n";
    }
    my ($charset) = ($response->{headers}{'content-type'} // '') =~ /charset\s*=\s*["']?([\w.:-]+)/i;
    $charset = 'UTF-8' unless $charset and Encode::find_encoding($charset);
    return Encode::decode($charset, $response->{content});
}

=head2 replace_file

Safely replace the contents of a file. The new content is written to a
temporary file alongside the target, the original is copied to C<$path.bak>,
and the temporary file is then renamed over the original. File permissions
of the original are preserved. Returns the path of the backup.

=cut
sub replace_file($path, $content) {
    my $tmp = "$path.new.$$";
    my $mode = (stat $path)[2];
    open my $fh, '>:encoding(UTF-8)', $tmp or die "Could not open $tmp for writing: $!";
    print $fh $content or die "Could not write to $tmp: $!";
    close $fh or die "Could not close $tmp: $!";
    chmod $mode & 07777, $tmp if defined $mode;
    my $backup = "$path.bak";
    if (-e $path) {
        copy($path, $backup) or do { unlink $tmp; die "Could not back up $path to $backup: $!" };
    }
    rename $tmp, $path or do { unlink $tmp; die "Could not replace $path: $!" };
    return $backup;
}

=head1 AUTHOR

Matt Oates, C<< <mattoates at gmail.com> >>

=head1 BUGS

Please report any bugs or feature requests to C<mattoates@gmail.com>, or through
GitHub issues at L<https://github.com/MattOates/melm/issues>.


=head1 SUPPORT

You can find documentation for this module with the perldoc command.

    perldoc ELM::Utils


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