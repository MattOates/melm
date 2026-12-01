# Keep in sync with Build.PL
requires 'perl', '5.020';
requires 'BioPerl', '1.7.2';
requires 'Class::Tiny', '1.004';
requires 'JSON::PP', '2.27';
requires 'HTTP::Tiny', '0.043'; # core; downloads ELM data
requires 'Pod::Usage', '1.69';
recommends 'Cpanel::JSON::XS', '4.0'; # much faster ELM library loading
recommends 'IO::Socket::SSL', '1.42'; # HTTPS, e.g. melm --upgrade from GitHub

on 'configure' => sub {
  requires 'Module::Build', '0.4004';
  requires 'Software::License', '0.103010';
};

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
