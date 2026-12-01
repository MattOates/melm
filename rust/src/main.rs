//! melm: mask and assign Eukaryotic Linear Motifs (ELM) in protein sequences.
//!
//! A Rust port of the Perl melm (bin/melm) with the same command line
//! options and output, sharing the same ~/.elm.json ELM library cache.

mod anchor;
mod assign;
mod cli;
mod fasta;
mod library;

use assign::{Assigner, Filters, Regions};
use clap::Parser;
use library::Library;
use std::io::{self, BufWriter, Write};
use std::process::ExitCode;

const VERSION: &str = concat!("v", env!("CARGO_PKG_VERSION"));

fn main() -> ExitCode {
    let options = match cli::Options::try_parse_from(cli::normalize_args(std::env::args())) {
        Ok(options) => options,
        Err(e) => {
            let _ = e.print();
            eprintln!("Fatal Error: Problem parsing command-line, see melm --help");
            return ExitCode::from(2);
        }
    };
    match run(options) {
        Ok(()) => ExitCode::SUCCESS,
        // e.g. `melm --assign big.fa | head`
        Err(Failure::Io(e)) if e.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(Failure::Io(e)) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
        Err(Failure::Message(message)) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

enum Failure {
    Message(String),
    Io(io::Error),
}
impl From<String> for Failure {
    fn from(message: String) -> Self {
        Failure::Message(message)
    }
}
impl From<&str> for Failure {
    fn from(message: &str) -> Self {
        Failure::Message(message.to_string())
    }
}
impl From<io::Error> for Failure {
    fn from(e: io::Error) -> Self {
        Failure::Io(e)
    }
}

fn run(o: cli::Options) -> Result<(), Failure> {
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());

    if o.help {
        out.write_all(cli::HELP.as_bytes())?;
        return Ok(out.flush()?);
    }
    if !(o.update || o.upgrade || o.list_classes || o.list_instances || !o.files.is_empty()) {
        writeln!(
            out,
            "mELM version {VERSION} by Matt Oates (C) 2014-2022. Please provide some sequence files to mask or assign ELM motifs to."
        )?;
        out.write_all(cli::USAGE.as_bytes())?;
        return Ok(out.flush()?);
    }

    // If we need ANCHOR make sure it's there first
    let anchor = anchor::Anchor::new(o.anchor_datapath.as_deref());
    if o.morf_filter || o.disorder_filter {
        anchor.check_installation()?;
    }

    if o.upgrade {
        return Err(
            "melm --upgrade isn't supported by this version yet. Download the latest release from \
                    https://github.com/MattOates/melm/releases/latest"
                .into(),
        );
    }

    // Load the local library, downloading it when asked to or when there isn't one yet
    let path = library::default_library_path();
    let mut library = Library::load(&path)?.unwrap_or_default();
    let mut updated = false;
    let update = |library: &mut Library| -> Result<(), String> {
        eprintln!("Updating ELM classes file {}", path.display());
        *library = Library::download()?;
        library.save(&path)?;
        Ok(())
    };
    if !library.is_loaded() {
        let legacy = library::home_dir().join(".elm.dat");
        if !o.update && legacy.exists() {
            eprintln!(
                "Found an older melm library cache at {}, which this version can't read",
                legacy.display()
            );
        }
        if !o.update {
            eprintln!(
                "Could not find an ELM library at {} so fetching a fresh one for the first time",
                path.display()
            );
        }
        update(&mut library)?;
        updated = true;
    } else if o.update {
        update(&mut library)?;
        updated = true;
    }
    if library.go_terms_version.is_none() {
        eprintln!("Local ELM cache has no GO term data, run `melm --update` to fetch it");
    }

    if o.go_filter.is_some() && library.go_terms_version.is_none() {
        if !updated {
            eprintln!("You're trying to use a GO filter with no cached GO data, trying to update to fetch GO data");
            update(&mut library)?;
        }
        if library.go_terms_version.is_none() {
            return Err(
                "Something appears to have failed with fetching GO data. Cannot proceed.".into(),
            );
        }
    }

    if o.list_classes {
        list_classes(&mut out, &library)?;
        return Ok(out.flush()?);
    }
    if o.list_instances {
        list_instances(&mut out, &library)?;
        return Ok(out.flush()?);
    }

    let filters = Filters {
        kind: o.r#type.clone(),
        max_class_expect: o.max_class_expect,
        min_elm_complexity: o.min_elm_complexity,
        max_elm_probability: o.max_elm_probability,
        logic_filter: o.logic_filter,
        morf_filter: o.morf_filter,
        disorder_filter: o.disorder_filter,
        go_filter: o.go_filter.clone(),
        organism_filter: o.organism_filter.clone(),
    };
    let mut assigner = Assigner::new(&library, filters);
    if o.verbose {
        eprintln!("Assigning {} ELM classes", assigner.class_count());
    }

    if o.assign {
        if o.gff3 {
            writeln!(out, "##gff-version 3")?;
        } else {
            writeln!(
                out,
                "seqid\telm_id\tstart\tend\telm_seq\tprob\tentropy\tentropy_rate"
            )?;
        }
    }

    let threshold = o.num_elms.unwrap_or(1);
    let mut gff_id = 1;
    for file in &o.files {
        for mut record in fasta::read(file)? {
            let regions = if o.morf_filter || o.disorder_filter {
                anchor.predict(&record.sequence)?
            } else {
                Regions::default()
            };
            let assignments = assigner.assign(&record.sequence, &regions);
            if o.assign {
                for a in &assignments {
                    if o.gff3 {
                        let accession = library
                            .elms
                            .get(&a.elm)
                            .map(|c| c.accession.as_str())
                            .unwrap_or_default();
                        writeln!(
                            out,
                            "{}\tmELM\tsequence_motif\t{}\t{}\t{}\t.\t.\tID={gff_id};Name={};Alias={accession}",
                            record.id,
                            a.start,
                            a.end,
                            assign::perl_number(a.prob),
                            a.elm
                        )?;
                        gff_id += 1;
                    } else {
                        writeln!(
                            out,
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            record.id,
                            a.elm,
                            a.start,
                            a.end,
                            a.seq,
                            assign::perl_number(a.prob),
                            assign::perl_number(a.entropy),
                            assign::perl_number(a.entropy_rate)
                        )?;
                    }
                }
            } else {
                let ranges = assign::collapse(
                    record.sequence.len(),
                    &assignments,
                    threshold,
                    !o.mask_motifs,
                );
                record.sequence = assign::mask(&record.sequence, &ranges, o.hard_mask);
                fasta::write(&mut out, &record)?;
            }
        }
    }
    Ok(out.flush()?)
}

fn list_classes(out: &mut impl Write, library: &Library) -> io::Result<()> {
    writeln!(
        out,
        "#Cached melm data for version {} of the ELM classes library",
        library.classes_version.as_deref().unwrap_or("")
    )?;
    writeln!(
        out,
        "#Accession\tType\tName\tDescription\tRegex\tExpectation"
    )?;
    for (name, c) in &library.elms {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}",
            c.accession,
            c.kind,
            name,
            c.description,
            c.regex.as_deref().unwrap_or(""),
            c.probability.as_deref().unwrap_or("")
        )?;
    }
    Ok(())
}

fn list_instances(out: &mut impl Write, library: &Library) -> io::Result<()> {
    writeln!(
        out,
        "#Cached melm data for version {} of the ELM instances library",
        library.instances_version.as_deref().unwrap_or("")
    )?;
    writeln!(
        out,
        "#Accession\tName\tPrimary UniProt Accession\tStart\tEnd\tSequence\tAssignment Logic"
    )?;
    for (name, c) in &library.elms {
        for i in &c.instances {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                i.accession, name, i.id, i.start, i.end, i.seq, i.logic
            )?;
        }
    }
    Ok(())
}
