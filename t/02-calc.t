#!/usr/bin/env perl
use v5.20.0;
use strict;
use warnings;
use Test::More;

use ELM::Calc qw(coverage any_overlap runencode);

is coverage(1, 5, 3, 8), 3, 'coverage of partially overlapping segments';
is coverage(1, 5, 6, 8), 0, 'coverage of disjoint segments is zero';
is coverage(2, 3, 1, 10), 2, 'coverage of a contained segment';

ok any_overlap(1, 5, [[10, 12], [3, 8]]), 'any_overlap finds an overlapping region';
ok !any_overlap(1, 5, [[6, 8]]), 'any_overlap is false with no overlap';
ok !any_overlap(1, 5, []), 'any_overlap is false with no regions';

is_deeply runencode([0, 1, 1, 0, 1], threshold => 1), [[2, 3], [5, 5]], 'runencode handles a trailing run';
is_deeply runencode('0.1,0.9,0.9,0.2'), [[2, 3]], 'runencode splits delimited strings with default threshold';

done_testing();
