//! Motif-level clustering: do matches of one ELM class pile up, or recur,
//! more than chance would give? This looks at where a class's matches fall,
//! not at the sequence between them, so it finds "landing strips" (the same
//! short motif recurring in unrelated spacer) that sequence self-similarity
//! (see `repeats`) can't.
//!
//! For a class in one protein:
//! - Overlapping matches are merged into **sites**, so a run of overlapping
//!   matches in, say, a proline-rich patch counts once.
//! - **Cluster scan**: for every run of consecutive sites i..j, the number of
//!   sites after the first, j-i, is compared with the expected number of
//!   matches over the positions after the first site up to the last, λ (the
//!   class's per-position probability, from `stats`, summed). The score is
//!   the Poisson upper tail P(N ≥ j-i | λ); the best (smallest) is kept.
//!   Choosing the best run makes this optimistic, so it should be calibrated
//!   against shuffled sequences.
//! - **Spacing** of the best run's sites: mean, standard deviation and
//!   coefficient of variation (about 1 for random placement, near 0 for
//!   regular spacing).

/// A merged motif site, 1-based inclusive
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Site {
    pub start: usize,
    pub end: usize,
}

/// Merge matches (1-based inclusive start, end; sorted by start or not)
/// whose spans overlap into sites
pub fn sites(matches: &[(usize, usize)]) -> Vec<Site> {
    let mut sorted = matches.to_vec();
    sorted.sort_unstable();
    let mut out: Vec<Site> = Vec::new();
    for (start, end) in sorted {
        match out.last_mut() {
            Some(last) if start <= last.end => last.end = last.end.max(end),
            _ => out.push(Site { start, end }),
        }
    }
    out
}

/// ln P(N ≥ n) for N ~ Poisson(λ)
pub fn ln_poisson_upper_tail(n: usize, lambda: f64) -> f64 {
    if n == 0 {
        return 0.0;
    }
    if lambda <= 0.0 {
        return f64::NEG_INFINITY;
    }
    let ln_lambda = lambda.ln();
    let ln_term = |k: usize| -lambda + k as f64 * ln_lambda - ln_factorial(k);
    if (n as f64) < lambda {
        // The tail is most of the mass: 1 - P(N < n)
        let lower: f64 = (0..n).map(|k| ln_term(k).exp()).sum();
        return (1.0 - lower).max(f64::MIN_POSITIVE).ln();
    }
    // Sum terms from n upwards, in log space, until they stop mattering
    let first = ln_term(n);
    let mut total = 1.0;
    let mut term = 1.0;
    let mut k = n;
    loop {
        k += 1;
        term *= lambda / k as f64;
        total += term;
        if term < 1e-17 * total {
            break;
        }
    }
    first + total.ln()
}

fn ln_factorial(k: usize) -> f64 {
    if k < 2 {
        return 0.0;
    }
    if k < 64 {
        return (2..=k).map(|i| (i as f64).ln()).sum();
    }
    // Stirling's series
    let x = k as f64 + 1.0;
    (x - 0.5) * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI).ln() + 1.0 / (12.0 * x)
        - 1.0 / (360.0 * x.powi(3))
}

/// The most surprising run of sites for one class
#[derive(Debug, Clone, PartialEq)]
pub struct Cluster {
    /// Index range into the sites, inclusive
    pub first: usize,
    pub last: usize,
    /// 1-based inclusive span, from the first site's start to the last's end
    pub start: usize,
    pub end: usize,
    pub sites: usize,
    /// Expected matches over the span after the first site
    pub expected: f64,
    /// -log10 Poisson tail of the sites after the first
    pub score: f64,
    pub mean_spacing: f64,
    pub spacing_sd: f64,
}

impl Cluster {
    /// Coefficient of variation of the spacing (NaN with fewer than 3 sites)
    pub fn spacing_cv(&self) -> f64 {
        if self.sites < 3 {
            f64::NAN
        } else {
            self.spacing_sd / self.mean_spacing
        }
    }
}

/// Find the most surprising run of at least `min_sites` sites spanning at
/// most `max_span` residues. `cumulative` is the running sum of the class's
/// per-position match probability (`cumulative[i]` = sum over positions
/// 0..i, 0-based), so the expected count over any span is a difference of
/// two entries. The span limit keeps this linear-ish in the number of sites
/// for very long proteins.
pub fn best_cluster(
    sites: &[Site],
    cumulative: &[f64],
    min_sites: usize,
    max_span: usize,
) -> Option<Cluster> {
    let mut best: Option<Cluster> = None;
    for i in 0..sites.len() {
        for j in (i + min_sites.max(2) - 1)..sites.len() {
            if sites[j].start - sites[i].start > max_span {
                break;
            }
            // Expected match starts strictly after the first site's start,
            // up to and including the last site's start (0-based positions)
            let from = sites[i].start; // 0-based index of the position after the first start
            let to = sites[j].start; // exclusive end = 0-based (last start) + 1
            let expected = cumulative[to] - cumulative[from];
            let observed = j - i;
            let score = -ln_poisson_upper_tail(observed, expected) / std::f64::consts::LN_10;
            if best.as_ref().map_or(true, |b| score > b.score) {
                let gaps: Vec<f64> = (i..j)
                    .map(|k| (sites[k + 1].start - sites[k].start) as f64)
                    .collect();
                let mean = gaps.iter().sum::<f64>() / gaps.len() as f64;
                let sd = (gaps.iter().map(|g| (g - mean).powi(2)).sum::<f64>() / gaps.len() as f64)
                    .sqrt();
                best = Some(Cluster {
                    first: i,
                    last: j,
                    start: sites[i].start,
                    end: sites[j].end,
                    sites: observed + 1,
                    expected,
                    score,
                    mean_spacing: mean,
                    spacing_sd: sd,
                });
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merges_overlapping_matches() {
        let s = sites(&[(10, 13), (1, 4), (3, 6), (7, 9), (20, 24)]);
        assert_eq!(
            s,
            vec![
                Site { start: 1, end: 6 },
                Site { start: 7, end: 9 },
                Site { start: 10, end: 13 },
                Site { start: 20, end: 24 }
            ]
        );
    }

    #[test]
    fn poisson_tail_matches_direct_sums() {
        let direct = |n: usize, l: f64| {
            1.0 - (0..n)
                .map(|k| (-l + k as f64 * l.ln() - ln_factorial(k)).exp())
                .sum::<f64>()
        };
        for &(n, l) in &[(1, 0.5), (3, 2.0), (5, 0.1), (10, 4.0), (2, 7.0)] {
            let got = ln_poisson_upper_tail(n, l).exp();
            let want = direct(n, l);
            assert!(
                (got - want).abs() < 1e-12 * want.max(1e-300) + 1e-15,
                "n {n} λ {l}: {got} vs {want}"
            );
        }
        // Far tails stay finite in log space
        assert!(ln_poisson_upper_tail(200, 0.01).is_finite());
        assert!((ln_factorial(100) - 363.739_375_555_563_47).abs() < 1e-9);
    }

    #[test]
    fn finds_a_dense_run_amid_sparse_sites() {
        // Uniform probability 0.001 per position over 1000 positions
        let cumulative: Vec<f64> = (0..=1000).map(|i| i as f64 * 0.001).collect();
        let mut matches = vec![(50, 53), (700, 703), (950, 953)];
        for k in 0..8 {
            matches.push((400 + 12 * k, 403 + 12 * k)); // 8 sites, every 12
        }
        let s = sites(&matches);
        let c = best_cluster(&s, &cumulative, 3, 1500).unwrap();
        assert!(best_cluster(&s, &cumulative, 3, 50).unwrap().sites < 8);
        assert_eq!((c.start, c.end, c.sites), (400, 487, 8));
        assert!((c.mean_spacing - 12.0).abs() < 1e-12 && c.spacing_cv() < 1e-12);
        assert!(c.score > 10.0, "{c:?}");
    }
}
