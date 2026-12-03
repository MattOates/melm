//! Prototype: find periodic repeat regions in protein sequences.
//!
//!   melm-repeats PROTEINS.fasta [--matrix edssmat62|identity] [--max-lag N]
//!                [--shuffles N] [--out-dir DIR]
//!
//! For each protein, computes the composition-corrected periodogram (see
//! melm::repeats), sets a threshold from block-shuffled copies of all the
//! input proteins (local composition kept, periodicity destroyed), and
//! reports repeat regions with their periods. With --out-dir, writes each
//! protein's periodogram (one row per lag of z-scores along the sequence,
//! then the best z and period per position) for plotting.

use melm::fasta;
use melm::repeats::{block_shuffle, periodogram, regions, Matrix, Settings};
use melm::stats::Rng;
use std::io::Write;

const TOLERANCE: f64 = 0.15;
const HARMONIC_RATIO: f32 = 0.8;
const MIN_Z: f32 = 4.0;
const BLOCK: usize = 40;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (mut matrix_name, mut max_lag, mut shuffles, mut out_dir, mut input) =
        ("edssmat62".to_string(), 150, 20u32, None, None);
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--matrix" => {
                matrix_name = args[i + 1].clone();
                i += 1;
            }
            "--max-lag" => {
                max_lag = args[i + 1].parse().expect("--max-lag N");
                i += 1;
            }
            "--shuffles" => {
                shuffles = args[i + 1].parse().expect("--shuffles N");
                i += 1;
            }
            "--out-dir" => {
                out_dir = Some(args[i + 1].clone());
                i += 1;
            }
            other => input = Some(other.to_string()),
        }
        i += 1;
    }
    let Some(input) = input else {
        eprintln!("usage: melm-repeats PROTEINS.fasta [--matrix edssmat62|identity] [--max-lag N] [--shuffles N] [--out-dir DIR]");
        std::process::exit(2);
    };
    let matrix = match matrix_name.as_str() {
        "edssmat62" => Matrix::edssmat62(),
        "identity" => Matrix::identity(),
        other => panic!("unknown matrix {other}"),
    };
    let settings = Settings {
        max_lag,
        ..Settings::default()
    };
    let records = fasta::read(&input).expect("proteins");

    // Null distribution: best z per position in block-shuffled proteins
    let started = std::time::Instant::now();
    let mut null: Vec<f32> = Vec::new();
    let mut rng = Rng::new(20261203);
    for record in &records {
        for _ in 0..shuffles {
            let shuffled = block_shuffle(record.sequence.as_bytes(), BLOCK, &mut rng);
            let p = periodogram(&shuffled, &matrix, &settings);
            null.extend(p.best(TOLERANCE, HARMONIC_RATIO, MIN_Z).iter().map(|b| b.1));
        }
    }
    null.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let quantile = |q: f64| null[((null.len() as f64 - 1.0) * q) as usize];
    let threshold = quantile(0.999);
    println!(
        "matrix {matrix_name}: null from {shuffles} block shuffles (blocks of {BLOCK}) of each protein, {} positions: \
         99th percentile z {:.1}, 99.9th {:.1} (threshold) [{:.1?}]\n",
        null.len(),
        quantile(0.99),
        threshold,
        started.elapsed()
    );

    for record in &records {
        let seq = record.sequence.as_bytes();
        let p = periodogram(seq, &matrix, &settings);
        let best = p.best(TOLERANCE, HARMONIC_RATIO, MIN_Z);
        let found = regions(&p, &best, threshold, 5, TOLERANCE);
        let name = record.id.split('|').nth(2).unwrap_or(&record.id);
        println!("{name} ({} aa):", seq.len());
        if found.is_empty() {
            println!("  no repeat regions");
        }
        for r in &found {
            let span = &record.sequence[r.start - 1..r.end];
            let preview: String = span.chars().take(70).collect();
            println!(
                "  {:>5}-{:<5} period {:>3}  max z {:>5.1}  {}{}",
                r.start,
                r.end,
                r.period,
                r.max_z,
                preview,
                if span.len() > 70 { "..." } else { "" }
            );
        }
        if let Some(dir) = &out_dir {
            std::fs::create_dir_all(dir).unwrap();
            let path = format!("{dir}/{name}.{matrix_name}.tsv");
            let mut f = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
            writeln!(f, "#threshold\t{threshold}").unwrap();
            for lag in p.lags() {
                let row: Vec<String> = (0..p.length)
                    .map(|i| format!("{:.2}", p.tolerant(lag, i, TOLERANCE)))
                    .collect();
                writeln!(f, "{lag}\t{}", row.join(",")).unwrap();
            }
            let bz: Vec<String> = best.iter().map(|b| format!("{:.2}", b.1)).collect();
            let bp: Vec<String> = best.iter().map(|b| b.0.to_string()).collect();
            writeln!(f, "best_z\t{}", bz.join(",")).unwrap();
            writeln!(f, "period\t{}", bp.join(",")).unwrap();
        }
    }
}
