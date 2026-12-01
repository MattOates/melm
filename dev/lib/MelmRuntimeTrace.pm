package MelmRuntimeTrace;
# Records every module loaded while a program actually runs, appending them
# to a trace file in the same format as App::FatPacker::Trace:
#
#   perl -Idev/lib -MMelmRuntimeTrace=path/to/trace bin/melm ...
#
# fatpack's own trace only compiles the script, so it misses modules that are
# required at run time, such as LWP's Net::HTTP when the first request is
# made. Missing those is why the v1.4.3 release could not download ELM data.
use strict;
use warnings;

my ($trace_file, %initial_inc);

sub import {
    (undef, $trace_file) = @_;
    die "usage: -MMelmRuntimeTrace=TRACE_FILE\n" unless $trace_file;
    %initial_inc = %INC;
}

END {
    return unless $trace_file;
    open my $fh, '>>', $trace_file or die "Couldn't append to $trace_file: $!";
    for my $inc (sort keys %INC) {
        next if exists $initial_inc{$inc};
        next unless defined $INC{$inc} and $INC{$inc} =~ /\Q$inc\E\z/;
        print $fh "$inc\n";
    }
    close $fh;
}

1;
