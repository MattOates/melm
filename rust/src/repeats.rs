//! Detecting periodic, repeat-like structure in protein sequence: a
//! substitution-aware, composition-corrected autocorrelation in sliding
//! windows (a "periodogram" over position and lag).
//!
//! For lag `d`, the raw score around position `i` is the sum of substitution
//! scores S(x_j, x_{j+d}) over pairs in a window centred on `i`: how well the
//! sequence there aligns with itself shifted by `d`, without gaps. With a
//! one-hot embedding this is the ordinary autocorrelation; a substitution
//! matrix (EDSSMat62, built from disordered regions) credits the
//! substitutions repeat copies tolerate.
//!
//! Low-complexity sequence scores highly at every lag just from its
//! composition, so each score is compared with its expectation under the
//! window's own composition q: mean n·μ and variance n·σ², where
//! μ = Σ q_a q_b S_ab and σ² = Σ q_a q_b S_ab² − μ². The resulting z-score
//! measures periodicity beyond what composition explains. Neighbouring
//! pairs aren't independent, so z isn't a calibrated normal deviate:
//! thresholds should come from shuffled sequences (see `block_shuffle`).
//!
//! Repeat units whose lengths vary smear a period across nearby lags, so
//! `Periodogram::tolerant` takes the maximum over a band of lags.

use crate::stats::{global_composition, Rng, ALPHABET};

/// A substitution matrix over the 20 standard amino acids
#[derive(Clone)]
pub struct Matrix {
    scores: [[f64; 20]; 20],
}

impl Matrix {
    /// Parse an NCBI-format matrix (header row of residue letters, then one
    /// row per residue; `#` comments). Only the 20 standard residues are kept.
    pub fn parse(text: &str) -> Result<Matrix, String> {
        let mut lines = text
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
        let header: Vec<u8> = lines
            .next()
            .ok_or("empty matrix")?
            .split_whitespace()
            .map(|t| t.as_bytes()[0])
            .collect();
        let mut scores = [[f64::NAN; 20]; 20];
        for line in lines {
            let mut fields = line.split_whitespace();
            let row = fields.next().ok_or("empty row")?.as_bytes()[0];
            let Some(r) = index(row) else { continue };
            for (col, value) in header.iter().zip(fields) {
                if let Some(c) = index(*col) {
                    scores[r][c] = value
                        .parse::<f64>()
                        .map_err(|e| format!("bad score {value}: {e}"))?;
                }
            }
        }
        if scores.iter().flatten().any(|s| s.is_nan()) {
            return Err("matrix doesn't cover all 20 standard amino acids".into());
        }
        Ok(Matrix { scores })
    }

    /// EDSSMat62 (Trivedi & Nagarajaram 2019), for disordered regions
    pub fn edssmat62() -> Matrix {
        Matrix::parse(include_str!("../data/EDSSMat62.txt")).expect("bundled EDSSMat62")
    }

    /// Identity: +1 for the same residue, 0 otherwise (plain autocorrelation)
    pub fn identity() -> Matrix {
        let mut scores = [[0.0; 20]; 20];
        (0..20).for_each(|i| scores[i][i] = 1.0);
        Matrix { scores }
    }

    /// The charge alphabet: +1 for residues of the same charge (K/R with
    /// K/R, D/E with D/E), -1 for opposite charges, 0 if either is neutral.
    /// The periodogram with this matrix finds periodic charge patterns
    /// whatever the residues.
    pub fn charge() -> Matrix {
        let q: Vec<f64> = ALPHABET
            .iter()
            .map(|&r| f64::from(crate::charge::charge(r)))
            .collect();
        let mut scores = [[0.0; 20]; 20];
        for a in 0..20 {
            for b in 0..20 {
                scores[a][b] = q[a] * q[b];
            }
        }
        Matrix { scores }
    }

    pub fn score(&self, a: usize, b: usize) -> f64 {
        self.scores[a][b]
    }
}

fn index(residue: u8) -> Option<usize> {
    ALPHABET
        .iter()
        .position(|&a| a == residue.to_ascii_uppercase())
}

#[derive(Debug, Clone)]
pub struct Settings {
    pub min_lag: usize,
    pub max_lag: usize,
    /// Windows span at least this many pairs either side of a position...
    pub min_half_window: usize,
    /// ...and at least this many periods either side, so each window sees
    /// several repeat units
    pub periods_per_half_window: f64,
    /// Residues' worth of global background added to window compositions
    pub pseudocount: f64,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            min_lag: 2,
            max_lag: 150,
            min_half_window: 20,
            periods_per_half_window: 1.5,
            pseudocount: 10.0,
        }
    }
}

impl Settings {
    pub fn half_window(&self, lag: usize) -> usize {
        self.min_half_window
            .max((self.periods_per_half_window * lag as f64).ceil() as usize)
    }
}

/// Composition-corrected periodicity, indexed `[lag - min_lag][position]`:
/// `z` (evidence that the window is periodic at that lag, growing with
/// window size) and `effect` (excess score per pair in standard deviations,
/// z/√n, comparable between lags whatever their window size)
pub struct Periodogram {
    pub min_lag: usize,
    pub length: usize,
    pub z: Vec<Vec<f32>>,
    pub effect: Vec<Vec<f32>>,
}

impl Periodogram {
    pub fn lags(&self) -> std::ops::RangeInclusive<usize> {
        self.min_lag..=self.min_lag + self.z.len().saturating_sub(1)
    }

    pub fn at(&self, lag: usize, position: usize) -> f32 {
        self.z[lag - self.min_lag][position]
    }

    fn band(&self, lag: usize, tolerance: f64) -> std::ops::RangeInclusive<usize> {
        let band = ((lag as f64 * tolerance).round() as usize).max(1);
        lag.saturating_sub(band).max(self.min_lag)..=(lag + band).min(*self.lags().end())
    }

    /// z at `lag`, tolerating unit length variation: the best z over lags
    /// within ±`tolerance` (fraction of the lag, at least ±1)
    pub fn tolerant(&self, lag: usize, position: usize, tolerance: f64) -> f32 {
        self.band(lag, tolerance)
            .map(|d| self.at(d, position))
            .fold(f32::NEG_INFINITY, f32::max)
    }

    /// At each position: the strongest tolerant z (is there periodicity
    /// here?) and the period (which lag?). The period comes from the raw
    /// effect sizes, which unlike z don't grow with window size: among lags
    /// that are local peaks with z of at least `min_z`, the shortest whose
    /// effect is within `harmonic_ratio` of the best, so a repeat of period
    /// p isn't reported as 2p or 3p.
    pub fn best(&self, tolerance: f64, harmonic_ratio: f32, min_z: f32) -> Vec<(usize, f32)> {
        let lags: Vec<usize> = self.lags().collect();
        (0..self.length)
            .map(|i| {
                let top_z = lags
                    .iter()
                    .map(|&d| self.tolerant(d, i, tolerance))
                    .fold(0.0f32, f32::max);
                let effect = |d: usize| self.effect[d - self.min_lag][i];
                let peaks: Vec<(usize, f32)> = lags
                    .iter()
                    .copied()
                    .filter(|&d| self.at(d, i) >= min_z)
                    .filter(|&d| {
                        let e = effect(d);
                        (d == self.min_lag || e >= effect(d - 1))
                            && (d == *self.lags().end() || e >= effect(d + 1))
                    })
                    .map(|d| (d, effect(d)))
                    .collect();
                let top_effect = peaks.iter().map(|p| p.1).fold(f32::NEG_INFINITY, f32::max);
                let period = peaks
                    .iter()
                    .find(|p| p.1 >= harmonic_ratio * top_effect)
                    .map_or(0, |p| p.0);
                (period, top_z)
            })
            .collect()
    }
}

/// Compute the periodogram of `sequence`
pub fn periodogram(sequence: &[u8], matrix: &Matrix, settings: &Settings) -> Periodogram {
    let length = sequence.len();
    let idx: Vec<Option<usize>> = sequence.iter().map(|&r| index(r)).collect();
    // Prefix residue counts, for window compositions
    let mut counts = vec![[0u32; 20]; length + 1];
    for (j, r) in idx.iter().enumerate() {
        counts[j + 1] = counts[j];
        if let Some(r) = r {
            counts[j + 1][*r] += 1;
        }
    }
    let prior = global_composition();
    let squared: Vec<[f64; 20]> = (0..20)
        .map(|a| std::array::from_fn(|b| matrix.score(a, b).powi(2)))
        .collect();

    let max_lag = settings.max_lag.min(length.saturating_sub(1));
    let mut z = Vec::new();
    let mut effect = Vec::new();
    for lag in settings.min_lag..=max_lag {
        // Pair scores and prefix sums over pair start positions
        let pairs = length - lag;
        let mut sum = vec![0.0f64; pairs + 1];
        let mut valid = vec![0u32; pairs + 1];
        for j in 0..pairs {
            let (s, v) = match (idx[j], idx[j + lag]) {
                (Some(a), Some(b)) => (matrix.score(a, b), 1),
                _ => (0.0, 0),
            };
            sum[j + 1] = sum[j] + s;
            valid[j + 1] = valid[j] + v;
        }
        let half = settings.half_window(lag);
        let mut row = vec![0.0f32; length];
        let mut effect_row = vec![0.0f32; length];
        for (i, (out, out_effect)) in row.iter_mut().zip(effect_row.iter_mut()).enumerate() {
            // Pairs starting in [i - half, i + half), within the sequence
            let js = i.saturating_sub(half).min(pairs);
            let je = (i + half).min(pairs);
            let n = (valid[je] - valid[js]) as f64;
            if n < 2.0 * lag as f64 || n < 10.0 {
                continue; // too few pairs to say anything
            }
            let observed = sum[je] - sum[js];
            // Composition of the residues those pairs cover
            let (lo, hi) = (js, je + lag);
            let total: f64 = (0..20)
                .map(|a| (counts[hi][a] - counts[lo][a]) as f64)
                .sum::<f64>()
                + settings.pseudocount;
            let q: [f64; 20] = std::array::from_fn(|a| {
                ((counts[hi][a] - counts[lo][a]) as f64 + settings.pseudocount * prior[a]) / total
            });
            let (mut mean, mut second) = (0.0, 0.0);
            for a in 0..20 {
                let (mut m, mut s2) = (0.0, 0.0);
                for b in 0..20 {
                    m += q[b] * matrix.score(a, b);
                    s2 += q[b] * squared[a][b];
                }
                mean += q[a] * m;
                second += q[a] * s2;
            }
            let variance = (second - mean * mean).max(1e-12);
            *out = ((observed - n * mean) / (n * variance).sqrt()) as f32;
            *out_effect = ((observed - n * mean) / (n * variance.sqrt())) as f32;
        }
        z.push(row);
        effect.push(effect_row);
    }
    Periodogram {
        min_lag: settings.min_lag,
        length,
        z,
        effect,
    }
}

/// A run of positions with periodicity above threshold
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    /// 1-based inclusive
    pub start: usize,
    pub end: usize,
    /// Most common period across the region's positions
    pub period: usize,
    pub max_z: f32,
}

/// Call repeat regions: runs of positions whose best tolerant z is at
/// least `threshold` (joining runs separated by up to `max_gap`), split
/// wherever the locally dominant period changes, so cassettes of different
/// periods that are adjacent or interleaved come out separately. Each
/// segment is given its most common period and trimmed to the positions
/// where that period itself is significant (windows grow with lag, so long
/// lags "see" a repeat from well outside it). Regions must span at least 1.5
/// periods.
pub fn regions(
    periodogram: &Periodogram,
    best: &[(usize, f32)],
    threshold: f32,
    max_gap: usize,
    tolerance: f64,
) -> Vec<Region> {
    // Periods count as the same when they differ by at most 15% of the
    // larger (at least 1): periods 9 and 11 stay apart, while a period that
    // wobbles between 97 and 112 stays together
    let same = |a: usize, b: usize| (a.abs_diff(b) as f64) <= (0.15 * a.max(b) as f64).max(1.0);
    // Harmonics (p and 2p, 3p): merged only where segments are adjacent, so a
    // cassette isn't split where its period estimate flips to a harmonic
    let harmonic = |a: usize, b: usize| {
        let (short, long) = (a.min(b).max(1), a.max(b));
        let k = (long as f64 / short as f64).round() as usize;
        k >= 2 && same(long, k * short)
    };
    // Positions either side whose periods vote on a position's local period
    const SMOOTH: usize = 10;
    let mut regions = Vec::new();
    let mut i = 0;
    while i < best.len() {
        if best[i].1 < threshold {
            i += 1;
            continue;
        }
        let (start, mut end, mut j) = (i, i, i + 1);
        while j < best.len() {
            if best[j].1 >= threshold {
                end = j;
            } else if j - end > max_gap {
                break;
            }
            j += 1;
        }
        i = end + 1;

        // Local period: the period most nearby positions agree with
        let raw: Vec<Option<usize>> = (start..=end)
            .map(|k| (best[k].1 >= threshold && best[k].0 > 0).then_some(best[k].0))
            .collect();
        let smoothed: Vec<Option<usize>> = (0..raw.len())
            .map(|k| {
                let window: Vec<usize> = raw
                    [k.saturating_sub(SMOOTH)..(k + SMOOTH + 1).min(raw.len())]
                    .iter()
                    .flatten()
                    .copied()
                    .collect();
                window.iter().copied().max_by_key(|&c| {
                    (
                        window.iter().filter(|&&p| same(c, p)).count(),
                        std::cmp::Reverse(c),
                    )
                })
            })
            .collect();
        // Segments with a consistent local period
        let mut segments: Vec<(usize, usize, usize)> = Vec::new();
        for (k, label) in smoothed.iter().enumerate() {
            match (label, segments.last_mut()) {
                (Some(p), Some(last)) if last.1 + 1 == k && same(*p, last.2) => last.1 = k,
                (Some(p), _) => segments.push((k, k, *p)),
                (None, _) => {}
            }
        }
        // Merge adjacent segments whose periods are harmonics of each other
        let mut merged: Vec<(usize, usize, usize)> = Vec::new();
        for seg in segments {
            match merged.last_mut() {
                Some(last)
                    if seg.0 <= last.1 + SMOOTH + 1
                        && (same(seg.2, last.2) || harmonic(seg.2, last.2)) =>
                {
                    // Keep the period of the longer part
                    if seg.1 - seg.0 > last.1 - last.0 {
                        last.2 = seg.2;
                    }
                    last.1 = seg.1;
                }
                _ => merged.push(seg),
            }
        }
        for (from, to, _) in merged {
            let mut votes = std::collections::HashMap::new();
            for p in raw[from..=to].iter().flatten() {
                *votes.entry(*p).or_insert(0usize) += 1;
            }
            let Some(period) = votes
                .into_iter()
                .max_by_key(|&(p, n)| (n, std::cmp::Reverse(p)))
                .map(|v| v.0)
            else {
                continue;
            };
            let (s0, e0) = (start + from, start + to);
            // Trim to where the period itself is significant
            let at_period = |k: usize| periodogram.tolerant(period, k, tolerance) >= threshold;
            let Some(first) = (s0..=e0).find(|&k| at_period(k)) else {
                continue;
            };
            let last = (s0..=e0).rev().find(|&k| at_period(k)).unwrap();
            let max_z = (first..=last)
                .map(|k| periodogram.tolerant(period, k, tolerance))
                .fold(f32::NEG_INFINITY, f32::max);
            if (last - first + 1) as f64 >= 1.5 * period as f64 {
                regions.push(Region {
                    start: first + 1,
                    end: last + 1,
                    period,
                    max_z,
                });
            }
        }
    }
    regions
}

/// Shuffle residues within consecutive blocks: keeps local composition,
/// destroys periodicity longer than about a block
pub fn block_shuffle(sequence: &[u8], block: usize, rng: &mut Rng) -> Vec<u8> {
    let mut out = sequence.to_vec();
    for chunk in out.chunks_mut(block.max(2)) {
        rng.shuffle(chunk);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn edssmat62_loads_and_is_symmetric() {
        let m = Matrix::edssmat62();
        for a in 0..20 {
            for b in 0..20 {
                assert_eq!(m.score(a, b), m.score(b, a));
            }
        }
        assert_eq!(m.score(index(b'W').unwrap(), index(b'W').unwrap()), 14.0);
        assert_eq!(m.score(index(b'S').unwrap(), index(b'T').unwrap()), 0.0);
    }

    fn random_sequence(rng: &mut Rng, length: usize) -> Vec<u8> {
        (0..length).map(|_| ALPHABET[rng.below(20)]).collect()
    }

    #[test]
    fn finds_an_inserted_repeat_and_its_period() {
        let mut rng = Rng::new(3);
        let mut seq = random_sequence(&mut rng, 150);
        // 8 copies of a 7-residue unit, as in RNA polymerase II's CTD
        seq.extend(b"YSPTSPS".repeat(8));
        seq.extend(random_sequence(&mut rng, 150));
        let p = periodogram(&seq, &Matrix::edssmat62(), &Settings::default());
        let best = p.best(0.15, 0.8, 4.0);
        let found = regions(&p, &best, 6.0, 5, 0.15);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].period, 7);
        assert!(found[0].start > 120 && found[0].end < 240, "{found:?}");
    }

    #[test]
    fn adjacent_cassettes_of_different_periods_are_separated() {
        let mut rng = Rng::new(21);
        let mutate = |rng: &mut Rng, unit: &[u8]| -> Vec<u8> {
            unit.iter()
                .map(|&r| {
                    if rng.below(10) == 0 {
                        ALPHABET[rng.below(20)]
                    } else {
                        r
                    }
                })
                .collect()
        };
        let mut seq = random_sequence(&mut rng, 80);
        for _ in 0..8 {
            let u = mutate(&mut rng, b"YSPTSPS");
            seq.extend(u);
        }
        for _ in 0..7 {
            let u = mutate(&mut rng, b"DPFGSAKSDEE");
            seq.extend(u);
        }
        for _ in 0..8 {
            let u = mutate(&mut rng, b"KPAFSFGAK");
            seq.extend(u);
        }
        seq.extend(random_sequence(&mut rng, 80));
        let p = periodogram(&seq, &Matrix::edssmat62(), &Settings::default());
        let found = regions(&p, &p.best(0.15, 0.8, 4.0), 5.0, 5, 0.15);
        let periods: Vec<usize> = found.iter().map(|r| r.period).collect();
        assert_eq!(periods, vec![7, 11, 9], "{found:?}");
        // Each region sits over its own block (blocks start at 81, 137, 214)
        assert!(found[0].start < 100 && found[0].end < 150, "{found:?}");
        assert!(found[1].start > 125 && found[1].end < 225, "{found:?}");
        assert!(found[2].start > 200, "{found:?}");
    }

    #[test]
    fn low_complexity_alone_is_not_periodic() {
        // A proline/serine rich stretch with no repeat: composition explains it
        let mut rng = Rng::new(5);
        let mut seq = random_sequence(&mut rng, 100);
        seq.extend((0..120).map(|_| if rng.below(3) == 0 { b'S' } else { b'P' }));
        seq.extend(random_sequence(&mut rng, 100));
        let p = periodogram(&seq, &Matrix::edssmat62(), &Settings::default());
        let found = regions(&p, &p.best(0.15, 0.8, 4.0), 6.0, 5, 0.15);
        assert!(found.is_empty(), "{found:?}");
    }

    #[test]
    fn tolerates_unit_length_variation() {
        // Units of 9 to 11 residues with a shared core
        let mut rng = Rng::new(9);
        let mut seq = random_sequence(&mut rng, 100);
        for _ in 0..12 {
            seq.extend(b"DPFSG");
            let filler = 4 + rng.below(3);
            seq.extend(random_sequence(&mut rng, filler));
            seq.extend(b"AP");
        }
        seq.extend(random_sequence(&mut rng, 100));
        let p = periodogram(&seq, &Matrix::edssmat62(), &Settings::default());
        let found = regions(&p, &p.best(0.15, 0.8, 4.0), 6.0, 5, 0.15);
        // The region is found; with unit lengths varying 11-13 the gapless
        // period estimate can land on a unit or a run of units
        assert_eq!(found.len(), 1, "{found:?}");
        assert!(found[0].start > 80 && found[0].end < 260, "{found:?}");
        assert!(
            found[0].period >= 11 && found[0].period % 11 <= 4 * (found[0].period / 11),
            "{found:?}"
        );
    }
}
