//! ostinato: motifs that recur through a protein, the units that carry
//! them, and the exceptions.
//!
//!   ostinato PROTEINS.fasta [options]            the report (see report.rs)
//!   ostinato bench stats LIBRARY.json INSTANCE_PROTEINS.fasta [options]
//!   ostinato bench clusters PROTEINS.fasta [options]
//!
//! An ostinato is a motif or phrase repeated persistently through a piece of
//! music, with variation around it. Per protein, the report finds repeat
//! cassettes (the sequence repeats; units aligned with gaps) carrying ELM
//! motifs in phase with the unit, plain repeats, motif-anchored arrays (an
//! ELM class held at many sites at varying spacing where the sequence does
//! not repeat), low-complexity tracts and coiled coils, and draws the
//! protein's architecture end to end. The bench subcommands re-run the
//! benchmarks of motif match statistics and motif clusters against ELM's
//! annotated instances.

mod bench_clusters;
mod bench_stats;
mod report;

const USAGE: &str = "usage:
  ostinato PROTEINS.fasta [--library LIB.json] [--disorder SCORES.tsv] [--threshold Z]
                          [--tsv DIR] [--json DIR] [--include-ordered] [--all-repeats]
                          [-Z N | --search-space N] [--max-scrambles N] [--motif-stats]
  ostinato bench stats LIBRARY.json INSTANCE_PROTEINS.fasta [--window N] [--shuffles N] [--out FILE]
  ostinato bench clusters PROTEINS.fasta [--library LIB.json] [--shuffles N] [--min-sites N]";

fn main() {
    let args: Vec<String> = std::env::args().collect();
    // Each subcommand sees its own name as argument 0, then its options
    let rest = |from: usize, name: &str| -> Vec<String> {
        std::iter::once(name.to_string())
            .chain(args.iter().skip(from).cloned())
            .collect()
    };
    match args.get(1).map(String::as_str) {
        None | Some("-h" | "--help" | "help") => {
            eprintln!("{USAGE}");
            std::process::exit(if args.len() > 1 { 0 } else { 2 });
        }
        Some("bench") => match args.get(2).map(String::as_str) {
            Some("stats") => bench_stats::run(rest(3, "ostinato bench stats")),
            Some("clusters") => {
                let mut a = rest(3, "ostinato bench clusters");
                a.push("--benchmark".to_string());
                bench_clusters::run(a)
            }
            _ => {
                eprintln!("{USAGE}");
                std::process::exit(2);
            }
        },
        Some("report") => report::run(rest(2, "ostinato")),
        Some(_) => report::run(rest(1, "ostinato")),
    }
}
