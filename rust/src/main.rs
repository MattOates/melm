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
            "mELM version {VERSION} by Matt Oates (C) 2014-2026. Please provide some sequence files to mask or assign ELM motifs to."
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
    let assigner = Assigner::new(&library, filters);
    let threads = thread_count();
    if o.verbose {
        eprintln!(
            "Assigning {} ELM classes using {threads} thread(s)",
            assigner.class_count()
        );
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

    let job = Job {
        options: &o,
        library: &library,
        assigner: &assigner,
        anchor: &anchor,
    };
    let mut gff_id = 1;
    for file in &o.files {
        let records = fasta::read(file)?;
        process_in_parallel(&job, &records, threads, |output| {
            match output {
                Output::Text(text) => out.write_all(text.as_bytes())?,
                Output::Gff(lines) => {
                    for (head, tail) in lines {
                        writeln!(out, "{head}ID={gff_id};{tail}")?;
                        gff_id += 1;
                    }
                }
            }
            Ok(())
        })?;
    }
    Ok(out.flush()?)
}

/// Worker threads: MELM_THREADS if set, otherwise one per CPU
fn thread_count() -> usize {
    std::env::var("MELM_THREADS")
        .ok()
        .and_then(|n| n.trim().parse::<usize>().ok())
        .filter(|n| *n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
}

/// Everything a worker needs to process one sequence
struct Job<'a> {
    options: &'a cli::Options,
    library: &'a Library,
    assigner: &'a Assigner<'a>,
    anchor: &'a anchor::Anchor,
}

/// A sequence's formatted output. GFF3 lines are split around the ID, which
/// is numbered in output order when written.
enum Output {
    Text(String),
    Gff(Vec<(String, String)>),
}

/// Assign (or mask) one sequence and format its output
fn process(
    job: &Job,
    caches: &mut assign::Caches,
    record: &fasta::Record,
) -> Result<Output, String> {
    let o = job.options;
    let regions = if o.morf_filter || o.disorder_filter {
        job.anchor.predict(&record.sequence)?
    } else {
        Regions::default()
    };
    let assignments = job.assigner.assign(caches, &record.sequence, &regions);
    if o.assign && o.gff3 {
        let lines = assignments
            .iter()
            .map(|a| {
                let accession = job
                    .library
                    .elms
                    .get(&a.elm)
                    .map(|c| c.accession.as_str())
                    .unwrap_or_default();
                (
                    format!(
                        "{}\tmELM\tsequence_motif\t{}\t{}\t{}\t.\t.\t",
                        record.id,
                        a.start,
                        a.end,
                        assign::perl_number(a.prob)
                    ),
                    format!("Name={};Alias={accession}", a.elm),
                )
            })
            .collect();
        return Ok(Output::Gff(lines));
    }
    let mut text = String::new();
    if o.assign {
        use std::fmt::Write as _;
        for a in &assignments {
            let _ = writeln!(
                text,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                record.id,
                a.elm,
                a.start,
                a.end,
                a.seq,
                assign::perl_number(a.prob),
                assign::perl_number(a.entropy),
                assign::perl_number(a.entropy_rate)
            );
        }
    } else {
        let ranges = assign::collapse(
            record.sequence.len(),
            &assignments,
            o.num_elms.unwrap_or(1),
            !o.mask_motifs,
        );
        let masked = fasta::Record {
            sequence: assign::mask(&record.sequence, &ranges, o.hard_mask),
            ..record.clone()
        };
        let mut bytes = Vec::new();
        fasta::write(&mut bytes, &masked).map_err(|e| e.to_string())?;
        text = String::from_utf8_lossy(&bytes).into_owned();
    }
    Ok(Output::Text(text))
}

/// Split the sequences between worker threads, each searching every ELM
/// class with its own regex caches, and hand their outputs to `write` in
/// input order (so output is the same whatever the number of threads).
fn process_in_parallel(
    job: &Job,
    records: &[fasta::Record],
    threads: usize,
    mut write: impl FnMut(Output) -> Result<(), Failure>,
) -> Result<(), Failure> {
    use std::collections::BTreeMap;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::mpsc;

    let threads = threads.clamp(1, records.len().max(1));
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    std::thread::scope(|scope| {
        let (sender, receiver) = mpsc::channel::<(usize, Result<Output, String>)>();
        for _ in 0..threads {
            let sender = sender.clone();
            let (next, stop) = (&next, &stop);
            scope.spawn(move || {
                let mut caches = job.assigner.caches();
                while !stop.load(Ordering::Relaxed) {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(record) = records.get(i) else { break };
                    if sender.send((i, process(job, &mut caches, record))).is_err() {
                        break;
                    }
                }
            });
        }
        drop(sender);

        // Write results in input order as they become available
        let mut pending = BTreeMap::new();
        let mut written = 0;
        let mut result = Ok(());
        for (i, output) in receiver {
            if result.is_err() {
                continue; // drain so workers can finish
            }
            pending.insert(i, output);
            while let Some(output) = pending.remove(&written) {
                written += 1;
                result = output.map_err(Failure::from).and_then(&mut write);
                if result.is_err() {
                    stop.store(true, Ordering::Relaxed);
                    break;
                }
            }
        }
        result
    })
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
