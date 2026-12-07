//! Calibration of tail estimates for the charge-block tests: for each
//! region, a long run of scrambles gives the empirical tail; the first
//! 20,000 draws give a negative binomial (count_tail) and a generalised
//! Pareto (gpd_tail, counts jittered by U(0,1)) estimate of the same tail.
//!
//!   cargo run --release --example charge_tail -- PROTEINS.fasta NAME:START-END ...

use melm::charge::{charges, null_draws, observed, Null};
use melm::stats::{count_tail, geometric_tail, gpd_tail, Rng};

const LONG: usize = 2_000_000;
const SHORT: usize = 20_000;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let records = melm::fasta::read(&args[1]).expect("proteins");
    let mut rng = Rng::new(42);
    println!(
        "{:<26} {:<6} {:<6} {:>4} {:>10} {:>10} {:>10} {:>10} {:>6}",
        "region", "null", "stat", "k", "empirical", "negbin", "gpd", "geometric", "n>=k"
    );
    for spec in &args[2..] {
        let (name, range) = spec.split_once(':').unwrap();
        let (a, b) = range.split_once('-').unwrap();
        let (a, b): (usize, usize) = (a.parse().unwrap(), b.parse().unwrap());
        let r = records.iter().find(|r| r.id.contains(name)).expect(name);
        let q = charges(r.sequence.as_bytes(), a, b);
        let obs = observed(&q, 10, 0.5);
        for null in [Null::Full, Null::Signs] {
            let draws = null_draws(&q, 10, 0.5, null, &mut rng, LONG);
            for (stat, pick, o) in [("blocks", 0, obs.0), ("signs", 1, obs.1)] {
                if null == Null::Full && pick == 1 {
                    continue;
                }
                let all: Vec<f64> = draws
                    .iter()
                    .map(|d| if pick == 0 { d.0 } else { d.1 } as f64)
                    .collect();
                let short = &all[..SHORT];
                let jittered: Vec<f64> = short
                    .iter()
                    .map(|&v| v + (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64)
                    .collect();
                // From the observed value down to where the long run has
                // plenty of counts, plus the observed value itself
                let max = all.iter().cloned().fold(0.0, f64::max) as usize;
                let mean = short.iter().sum::<f64>() / short.len() as f64;
                let mut ks: Vec<usize> = ((mean.ceil() as usize + 1)..=max.max(o)).collect();
                ks.retain(|&k| k >= o.saturating_sub(4) || k == o);
                for k in ks {
                    let n = all.iter().filter(|&&v| v >= k as f64).count();
                    let emp = n as f64 / LONG as f64;
                    let nb = count_tail(short, k as f64);
                    let gpd = gpd_tail(&jittered, k as f64, 1000).unwrap_or(f64::NAN);
                    let geo = geometric_tail(short, k as f64, 10);
                    println!(
                        "{:<26} {:<6} {:<6} {:>3}{} {:>10.2e} {:>10.2e} {:>10.2e} {:>10.2e} {:>6}",
                        spec,
                        format!("{null:?}"),
                        stat,
                        k,
                        if k == o { "*" } else { " " },
                        emp,
                        nb,
                        gpd,
                        geo,
                        n
                    );
                }
            }
        }
    }
}
