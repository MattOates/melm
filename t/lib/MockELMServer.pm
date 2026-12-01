package MockELMServer;
# Replaces ELM::Utils::get_www with canned elm.eu.org responses, so library
# updates can be tested offline. Load it before ELM (also works via
# PERL5OPT=-MMockELMServer for bin/melm). Every URL fetched is appended to
# the file named in $ENV{MOCK_ELM_LOG}, if set.
use v5.20.0;
use strict;
use warnings;
use utf8;
use ELM::Utils ();

# Canned responses live in MockELMData (no dependencies) so dev/ scripts
# can also write them out as a static mock of the ELM site
use MockELMData;
our %RESPONSES;
*RESPONSES = \%MockELMData::RESPONSES;

{
    no warnings 'redefine';
    *ELM::Utils::get_www = sub {
        my ($url) = @_;
        if (my $log = $ENV{MOCK_ELM_LOG}) {
            open my $fh, '>>', $log or die "Cannot write $log: $!";
            print $fh "$url\n";
            close $fh;
        }
        for my $path (keys %RESPONSES) {
            return $RESPONSES{$path} if $url =~ m{^https?://.+?/\Q$path\E(?:\?|$)};
        }
        die "MockELMServer: unexpected URL $url\n";
    };
}

1;
