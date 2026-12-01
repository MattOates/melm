requires 'LWP::UserAgent', '6.15';
requires 'BioPerl';
requires 'Class::Tiny', '1.004';

requires 'Pod::Usage', '1.69';

on 'test' => sub {
  requires 'Test::More', '0.96';
};

# Author/release tooling, installed in CI with cpanm --with-develop
on 'develop' => sub {
  requires 'Test::Pod::Coverage', '1.10';
  requires 'Test::Pod', '1.51';
  requires 'Test::CheckManifest', '0.9';
  requires 'Devel::Cover', '1.23';
  requires 'Devel::Cover::Report::Coveralls', '0.11';
};
