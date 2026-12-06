//! Per-residue disorder, so repeat analysis can concentrate on disordered
//! regions and leave folded repeat domains aside.
//!
//! The built-in predictor is **FoldIndex** (Prilusky et al. 2005,
//! Bioinformatics 21:3435), the charge-hydropathy rule of Uversky et al.
//! (2000) in a sliding window:
//!
//!   FoldIndex = 2.785 <H> - |<R>| - 1.151
//!
//! where <H> is the window's mean Kyte-Doolittle hydropathy rescaled to 0-1
//! and <R> its mean net charge (K, R +1; D, E -1). Negative means likely
//! disordered. It is simple, transparent and fast, but less accurate than
//! modern predictors, so scores from any of them (AIUPred, metapredict, or
//! 1 - pLDDT/100 from AlphaFold models, ...) can be loaded instead with
//! `read_scores`: per-residue values in 0-1 where at least 0.5 means
//! disordered.

use std::collections::HashMap;

/// Kyte-Doolittle hydropathy
pub fn kyte_doolittle(residue: u8) -> Option<f64> {
    Some(match residue.to_ascii_uppercase() {
        b'I' => 4.5,
        b'V' => 4.2,
        b'L' => 3.8,
        b'F' => 2.8,
        b'C' => 2.5,
        b'M' => 1.9,
        b'A' => 1.8,
        b'G' => -0.4,
        b'T' => -0.7,
        b'S' => -0.8,
        b'W' => -0.9,
        b'Y' => -1.3,
        b'P' => -1.6,
        b'H' => -3.2,
        b'E' | b'Q' | b'D' | b'N' => -3.5,
        b'K' => -3.9,
        b'R' => -4.5,
        _ => return None,
    })
}

fn charge(residue: u8) -> f64 {
    match residue.to_ascii_uppercase() {
        b'K' | b'R' => 1.0,
        b'D' | b'E' => -1.0,
        _ => 0.0,
    }
}

/// FoldIndex per residue over a centred window (51 by default, shrinking
/// at the ends). Negative values suggest disorder.
pub fn fold_index(sequence: &[u8], window: usize) -> Vec<f64> {
    let n = sequence.len();
    let half = window / 2;
    // Prefix sums of rescaled hydropathy, charge and counted residues
    let (mut h, mut q, mut k) = (vec![0.0; n + 1], vec![0.0; n + 1], vec![0usize; n + 1]);
    for (i, &r) in sequence.iter().enumerate() {
        let kd = kyte_doolittle(r);
        h[i + 1] = h[i] + kd.map_or(0.0, |v| (v + 4.5) / 9.0);
        q[i + 1] = q[i] + if kd.is_some() { charge(r) } else { 0.0 };
        k[i + 1] = k[i] + kd.is_some() as usize;
    }
    (0..n)
        .map(|i| {
            let (lo, hi) = (i.saturating_sub(half), (i + half + 1).min(n));
            let count = (k[hi] - k[lo]).max(1) as f64;
            let mean_h = (h[hi] - h[lo]) / count;
            let mean_r = (q[hi] - q[lo]) / count;
            2.785 * mean_h - mean_r.abs() - 1.151
        })
        .collect()
}

/// Per-residue disorder in 0-1 (at least 0.5 = disordered) from FoldIndex:
/// a logistic squash of -FoldIndex, so 0 maps to 0.5
pub fn foldindex_disorder(sequence: &[u8]) -> Vec<f64> {
    fold_index(sequence, 51)
        .into_iter()
        .map(|f| 1.0 / (1.0 + (8.0 * f).exp()))
        .collect()
}

/// Read per-residue disorder scores from a TSV of `protein<TAB>position<TAB>score`
/// (1-based positions, scores 0-1, at least 0.5 = disordered; `#` comments
/// and a non-numeric header line are skipped). Proteins are keyed by the
/// first column as given.
pub fn read_scores(path: &str) -> Result<HashMap<String, Vec<(usize, f64)>>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out: HashMap<String, Vec<(usize, f64)>> = HashMap::new();
    for line in text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
    {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 {
            continue;
        }
        if let (Ok(pos), Ok(score)) = (f[1].trim().parse::<usize>(), f[2].trim().parse::<f64>()) {
            out.entry(f[0].to_string()).or_default().push((pos, score));
        }
    }
    Ok(out)
}

/// Turn imported (position, score) pairs into a per-residue vector for a
/// sequence of `length`, filling gaps with FoldIndex-based values
pub fn from_scores(scores: &[(usize, f64)], fallback: &[f64]) -> Vec<f64> {
    let mut out = fallback.to_vec();
    for &(pos, score) in scores {
        if pos >= 1 && pos <= out.len() {
            out[pos - 1] = score;
        }
    }
    out
}

/// Fraction of positions start..=end (1-based) with disorder at least 0.5
pub fn fraction_disordered(disorder: &[f64], start: usize, end: usize) -> f64 {
    let span = &disorder[start - 1..end];
    span.iter().filter(|&&d| d >= 0.5).count() as f64 / span.len().max(1) as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn charged_low_hydropathy_is_disordered_and_hydrophobic_is_not() {
        let disordered = b"EEKKSPSEDKKPESSEEKPKSDEEKSPKEESKKPEDS".repeat(3);
        let folded = b"MVLSAIGLLVAFIGTVLALWAVGIAFLIVGALAVLF".repeat(3);
        assert!(fold_index(&disordered, 51).iter().all(|&f| f < 0.0));
        assert!(fold_index(&folded, 51).iter().all(|&f| f > 0.0));
        assert!(foldindex_disorder(&disordered).iter().all(|&d| d > 0.5));
        assert!(foldindex_disorder(&folded).iter().all(|&d| d < 0.5));
    }

    #[test]
    fn imported_scores_override_the_fallback() {
        let merged = from_scores(&[(2, 0.9), (9, 0.1)], &[0.2, 0.2, 0.2]);
        assert_eq!(merged, vec![0.2, 0.9, 0.2]);
        assert!((fraction_disordered(&[0.9, 0.1, 0.6, 0.4], 1, 4) - 0.5).abs() < 1e-12);
    }
}
