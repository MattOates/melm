#!/usr/bin/env perl
# Write the canned ELM responses from t/lib/MockELMData.pm into DIR, laid out
# like elm.eu.org, so it can be served over HTTP as a mock ELM site.
#
#   perl -It/lib dev/mock-elm-site.pl DIR
use strict;
use warnings;
use File::Basename qw(dirname);
use File::Path qw(make_path);
use MockELMData;

my $dir = shift or die "usage: $0 DIR\n";
for my $path (sort keys %MockELMData::RESPONSES) {
    my $file = "$dir/$path";
    make_path(dirname($file));
    open my $fh, '>:encoding(UTF-8)', $file or die "Couldn't write $file: $!";
    print $fh $MockELMData::RESPONSES{$path};
    close $fh;
}
