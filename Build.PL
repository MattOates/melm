use 5.020;
use strict;
use warnings;
use Module::Build 0.4004;

my $builder = Module::Build->new(
    module_name         => 'ELM',
    dist_version_from   => 'lib/ELM.pm',
    # AGPL isn't one of Module::Build's built in licenses, so it is
    # resolved through Software::License (hence the configure requirement)
    license             => 'AGPL_3',
    dist_author         => 'Matt Oates <mattoates@gmail.com>',
    dist_abstract       => 'CLI tool for assigning Eukaryotic Linear Motifs from the ELM.eu.org database',
    script_files        => ['bin/melm'],

    configure_requires  => {
        'Module::Build'     => '0.4004',
        'Software::License' => '0.103010',
    },
    requires            => {
        'perl'           => '5.020',
        'BioPerl'        => '1.7.2',
        'Class::Tiny'    => '1.004',
        'JSON::PP'       => '2.27',
        'HTTP::Tiny'     => '0.043',
        'Pod::Usage'     => '1.69',
    },
    recommends          => {
        # ~50x faster loading of the ELM library cache than core JSON::PP
        'Cpanel::JSON::XS'     => '4.0',
        # HTTPS, e.g. melm --upgrade from GitHub
        'IO::Socket::SSL'      => '1.42',
    },
    # Author tooling (POD and coverage) lives in the cpanfile develop phase
    test_requires       => {
        'Test::More' => '0.96',
    },

    meta_merge          => {
        resources => {
            homepage   => 'https://github.com/MattOates/melm',
            repository => 'https://github.com/MattOates/melm.git',
            bugtracker => 'https://github.com/MattOates/melm/issues',
        },
    },
    add_to_cleanup      => ['ELM-*', 'cover_db'],
);

$builder->create_build_script();

