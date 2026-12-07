//! Local structural context from sequence: per-residue propensity tracks
//! (hydropathy, charge, helix and strand propensity, Pro/Gly content,
//! predicted disorder), standardised and averaged in flank bins, and a test of whether
//! the context around a set of sites is more alike than around random
//! anchor points in the same stretch.
//!
//! This asks whether the *structure* around a protein's repeated motifs
//! repeats across the copies when their *sequence* does not: different residues with the same
//! physico-chemistry give similar tracks.

use crate::disorder::kyte_doolittle;
use crate::stats::{permutation_p, PermutationP, Rng};

/// Names of the tracks, in order
pub const TRACKS: [&str; 6] = [
    "hydropathy",
    "charge",
    "helix",
    "strand",
    "Pro/Gly",
    "disorder",
];

/// Helix propensity: minus the Pace & Scholtz (1998) free energy penalty
/// relative to Ala (kcal/mol), so higher is more helical
fn helix(residue: u8) -> f64 {
    -match residue.to_ascii_uppercase() {
        b'A' => 0.0,
        b'L' | b'R' => 0.21,
        b'M' => 0.24,
        b'K' => 0.26,
        b'Q' => 0.39,
        b'E' => 0.40,
        b'I' => 0.41,
        b'W' => 0.49,
        b'S' => 0.50,
        b'Y' => 0.53,
        b'F' => 0.54,
        b'H' | b'V' => 0.61,
        b'N' => 0.65,
        b'T' => 0.66,
        b'C' => 0.68,
        b'D' => 0.69,
        b'G' => 1.0,
        b'P' => 3.16,
        _ => 0.6,
    }
}

/// Strand propensity: Chou & Fasman P(beta)
fn strand(residue: u8) -> f64 {
    match residue.to_ascii_uppercase() {
        b'V' => 1.70,
        b'I' => 1.60,
        b'Y' => 1.47,
        b'F' => 1.38,
        b'W' => 1.37,
        b'L' => 1.30,
        b'C' | b'T' => 1.19,
        b'Q' => 1.10,
        b'M' => 1.05,
        b'R' => 0.93,
        b'N' => 0.89,
        b'H' => 0.87,
        b'A' => 0.83,
        b'S' | b'G' => 0.75,
        b'K' => 0.74,
        b'P' => 0.55,
        b'D' => 0.54,
        b'E' => 0.37,
        _ => 1.0,
    }
}

fn charge(residue: u8) -> f64 {
    match residue.to_ascii_uppercase() {
        b'K' | b'R' => 1.0,
        b'D' | b'E' => -1.0,
        _ => 0.0,
    }
}

fn pro_gly(residue: u8) -> f64 {
    f64::from(u8::from(matches!(
        residue.to_ascii_uppercase(),
        b'P' | b'G'
    )))
}

/// Per-residue tracks, standardised over the protein: `tracks[t][i]` for
/// track t at residue i (0-based). Not smoothed: profiles average them over
/// flank bins, so a site's own residues never leak into its context.
pub fn tracks(seq: &[u8], disorder: &[f64]) -> Vec<Vec<f64>> {
    let raw: Vec<Vec<f64>> = vec![
        seq.iter()
            .map(|&r| kyte_doolittle(r).unwrap_or(0.0))
            .collect(),
        seq.iter().map(|&r| charge(r)).collect(),
        seq.iter().map(|&r| helix(r)).collect(),
        seq.iter().map(|&r| strand(r)).collect(),
        seq.iter().map(|&r| pro_gly(r)).collect(),
        (0..seq.len())
            .map(|i| disorder.get(i).copied().unwrap_or(0.5))
            .collect(),
    ];
    raw.into_iter()
        .map(|t| {
            let n = t.len().max(1) as f64;
            let mean = t.iter().sum::<f64>() / n;
            let sd = (t.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n).sqrt();
            t.iter().map(|x| (x - mean) / sd.max(1e-9)).collect()
        })
        .collect()
}

/// Width of a flank bin
pub const BIN: usize = 4;

/// Context profile of a site (1-based start, end): every track averaged
/// over `bins` bins of BIN residues before the start and after the end
/// (None where a bin runs off the sequence)
fn profile(tracks: &[Vec<f64>], site: (usize, usize), bins: usize) -> Vec<Option<f64>> {
    let n = tracks[0].len();
    let mut out = Vec::with_capacity(tracks.len() * 2 * bins);
    for t in tracks {
        for b in 0..bins {
            // residues start-1-b*BIN down to start-(b+1)*BIN
            let far = (b + 1) * BIN;
            out.push((site.0 > far).then(|| {
                (site.0 - far..site.0 - b * BIN)
                    .map(|p| t[p - 1])
                    .sum::<f64>()
                    / BIN as f64
            }));
        }
        for b in 0..bins {
            let (from, to) = (site.1 + 1 + b * BIN, site.1 + (b + 1) * BIN);
            out.push((to <= n).then(|| (from..=to).map(|p| t[p - 1]).sum::<f64>() / BIN as f64));
        }
    }
    out
}

/// Mean squared difference between the context profiles of all pairs of
/// sites (over the dimensions both have): lower is more alike
pub fn dispersion(tracks: &[Vec<f64>], sites: &[(usize, usize)], bins: usize) -> f64 {
    let profiles: Vec<Vec<Option<f64>>> = sites.iter().map(|&s| profile(tracks, s, bins)).collect();
    let (mut total, mut pairs) = (0.0, 0usize);
    for i in 0..profiles.len() {
        for j in i + 1..profiles.len() {
            let (mut d, mut m) = (0.0, 0usize);
            for (a, b) in profiles[i].iter().zip(&profiles[j]) {
                if let (Some(a), Some(b)) = (a, b) {
                    d += (a - b).powi(2);
                    m += 1;
                }
            }
            if m > 0 {
                total += d / m as f64;
                pairs += 1;
            }
        }
    }
    total / pairs.max(1) as f64
}

/// Is the context around `sites` (`bins` bins of BIN residues each side)
/// more alike than around as many anchors placed at random in `lo..=hi`
/// (with the sites' lengths)? `first` draws, tenfold more while extreme,
/// up to `max`, then the tail extrapolated. Returns the observed
/// dispersion, the null mean and the p-value.
#[allow(clippy::too_many_arguments)]
pub fn shared(
    tracks: &[Vec<f64>],
    sites: &[(usize, usize)],
    lo: usize,
    hi: usize,
    bins: usize,
    rng: &mut Rng,
    first: usize,
    max: usize,
) -> (f64, f64, PermutationP) {
    // The sites' own residues are set to the protein mean (0), so motif
    // residues inside random anchors' flanks don't make the null look
    // more varied than the sites, whose flanks never hold a site
    let mut masked = tracks.to_vec();
    for t in masked.iter_mut() {
        for &(start, end) in sites {
            for p in start..=end.min(t.len()) {
                t[p - 1] = 0.0;
            }
        }
    }
    let tracks = &masked;
    let observed = dispersion(tracks, sites, bins);
    let (mut null_sum, mut draws) = (0.0, 0usize);
    // Lower dispersion is more extreme: test its negation
    let p = permutation_p(-observed, first, max, || {
        let random: Vec<(usize, usize)> = sites
            .iter()
            .map(|s| {
                let start = lo + rng.below(hi - lo + 1);
                (start, start + (s.1 - s.0))
            })
            .collect();
        let d = dispersion(tracks, &random, bins);
        null_sum += d;
        draws += 1;
        -d
    });
    (observed, null_sum / draws.max(1) as f64, p)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fill(rng: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"KSGKSGNQ"[rng.below(8)]).collect()
    }

    /// DPF sites in a K/S/G background, with flanks drawn from `before`
    /// and `after` (None: from the background)
    fn build(
        rng: &mut Rng,
        before: Option<&[u8]>,
        after: Option<&[u8]>,
    ) -> (Vec<u8>, Vec<(usize, usize)>) {
        let mut seq = fill(rng, 30);
        let mut sites = Vec::new();
        for _ in 0..8 {
            let b: Vec<u8> = match before {
                Some(set) => (0..6).map(|_| set[rng.below(set.len())]).collect(),
                None => fill(rng, 6),
            };
            seq.extend(&b);
            let start = seq.len() + 1;
            seq.extend(b"DPF");
            sites.push((start, start + 2));
            let a: Vec<u8> = match after {
                Some(set) => (0..6).map(|_| set[rng.below(set.len())]).collect(),
                None => fill(rng, 6),
            };
            seq.extend(&a);
            let gap = 5 + rng.below(20);
            seq.extend(fill(rng, gap));
        }
        seq.extend(fill(rng, 30));
        (seq, sites)
    }

    #[test]
    fn same_physico_chemistry_different_residues_is_shared() {
        let mut rng = Rng::new(11);
        // Hydrophobic before, acidic after, residues varied
        let (seq, sites) = build(&mut rng, Some(b"ILVF"), Some(b"DE"));
        let t = tracks(&seq, &vec![0.9; seq.len()]);
        let p = shared(&t, &sites, sites[0].0, sites[7].1, 2, &mut rng, 200, 20_000)
            .2
            .p;
        assert!(p <= 0.01, "p {p}");
        // Flanks from the background: not shared
        let (seq, sites) = build(&mut rng, None, None);
        let t = tracks(&seq, &vec![0.9; seq.len()]);
        let p = shared(&t, &sites, sites[0].0, sites[7].1, 2, &mut rng, 200, 20_000)
            .2
            .p;
        assert!(p > 0.05, "p {p}");
    }

    #[test]
    fn background_flanks_are_called_shared_at_about_the_nominal_rate() {
        let mut rng = Rng::new(5);
        let calls = (0..100)
            .filter(|_| {
                let (seq, sites) = build(&mut rng, None, None);
                let t = tracks(&seq, &vec![0.9; seq.len()]);
                shared(&t, &sites, sites[0].0, sites[7].1, 2, &mut rng, 100, 100)
                    .2
                    .p
                    <= 0.05
            })
            .count();
        assert!(calls <= 12, "{calls} of 100 at p <= 0.05");
    }
}
