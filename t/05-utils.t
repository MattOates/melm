#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
no warnings 'experimental::signatures';
use feature 'signatures';
use Test::More;
use File::Temp qw(tempdir);

use ELM::Utils qw(replace_file);

my $dir = tempdir(CLEANUP => 1);
my $path = "$dir/melm";
open my $fh, '>', $path or die $!;
print $fh "old\n";
close $fh;
chmod 0755, $path;

my $backup = replace_file($path, "new\n");
is $backup, "$path.bak", 'backup path returned';

sub slurp($p) { open my $fh, '<', $p or die $!; local $/; <$fh> }
is slurp($path), "new\n", 'file replaced';
is slurp($backup), "old\n", 'original backed up';
is((stat $path)[2] & 07777, 0755, 'permissions preserved');
is_deeply [ grep { /\.new\./ } glob("$dir/*") ], [], 'no temp files left behind';

done_testing();
