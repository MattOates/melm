//! Charge patterning of disordered regions: blocks of like charge (as
//! Lyons et al. 2023 define them), whether there are more than scrambles
//! of the region give, and whether acidic and basic blocks are arranged
//! non-randomly given where the charges sit.
//!
//! Prompted by Lyons et al. 2023 (Cell 186:327), where alternating blocks
//! of acidic and basic residues in IDRs (MED1 and its partners) direct
//! selective partitioning into condensates. The residues need not repeat:
//! this is a pattern in the charge alphabet (+ K/R, - D/E, 0 the rest).

use crate::stats::Rng;

/// +1 for K/R, -1 for D/E, 0 otherwise
pub fn charge(residue: u8) -> i8 {
    match residue.to_ascii_uppercase() {
        b'K' | b'R' => 1,
        b'D' | b'E' => -1,
        _ => 0,
    }
}

/// A run of like net charge, 1-based inclusive
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Block {
    pub sign: i8,
    pub start: usize,
    pub end: usize,
}

/// Charge blocks as Lyons et al. 2023 define them: every `window`-residue
/// window whose net charge per residue is at least `threshold` in
/// magnitude (0.5 in 10 residues: a net 5 charges) is a block of that
/// sign, and overlapping windows of the same sign are merged. `offset` is
/// the 1-based position of q[0].
pub fn blocks(q: &[i8], window: usize, threshold: f64, offset: usize) -> Vec<Block> {
    let mut out: Vec<Block> = Vec::new();
    if q.len() < window {
        return out;
    }
    let mut sum: i32 = q[..window].iter().map(|&c| c as i32).sum();
    for i in 0..=q.len() - window {
        if i > 0 {
            sum += q[i + window - 1] as i32 - q[i - 1] as i32;
        }
        let ncpr = sum as f64 / window as f64;
        let sign = if ncpr >= threshold {
            1
        } else if ncpr <= -threshold {
            -1
        } else {
            continue;
        };
        let (start, end) = (offset + i, offset + i + window - 1);
        match out.last_mut() {
            Some(b) if b.sign == sign && start <= b.end + 1 => b.end = end,
            _ => out.push(Block { sign, start, end }),
        }
    }
    out
}

/// Number of blocks and of neighbouring blocks with opposite sign
fn statistics(q: &[i8], window: usize, threshold: f64) -> (usize, usize) {
    let b = blocks(q, window, threshold, 1);
    let alternations = b.windows(2).filter(|w| w[0].sign != w[1].sign).count();
    (b.len(), alternations)
}

#[derive(Debug, Clone)]
pub struct ChargePattern {
    pub start: usize,
    pub end: usize,
    /// Fraction of charged residues and net charge per residue
    pub fcr: f64,
    pub ncpr: f64,
    pub blocks: Vec<Block>,
    /// Neighbouring blocks of opposite sign
    pub alternations: usize,
    /// Charges clustered into blocks: the chance of as many blocks when the
    /// region's residues are scrambled (composition kept), and the mean
    pub blocks_p: f64,
    pub blocks_null: f64,
    /// Acidic and basic blocks arranged non-randomly: the chance of as many
    /// blocks, and of as many sign changes, when the signs are shuffled
    /// among the charged positions (Lyons et al.'s "charge scramble")
    pub sign_blocks_p: f64,
    pub sign_alternation_p: f64,
    /// Benjamini-Hochberg q-values across all regions of a run, filled in
    /// by the caller: charges clustered into blocks, and acidic and basic
    /// blocks arranged non-randomly (the smaller sign-shuffle p, doubled)
    pub blocks_q: f64,
    pub arrangement_q: f64,
}

impl ChargePattern {
    /// p-value for the acidic/basic arrangement: the smaller of the two
    /// sign-shuffle tests, Bonferroni-corrected for the two
    pub fn arrangement_p(&self) -> f64 {
        (2.0 * self.sign_blocks_p.min(self.sign_alternation_p)).min(1.0)
    }
}

impl ChargePattern {
    /// Blocks as text, e.g. "+993-1002 -1322-1331"
    pub fn block_string(&self) -> String {
        self.blocks
            .iter()
            .map(|b| {
                format!(
                    "{}{}-{}",
                    if b.sign > 0 { '+' } else { '-' },
                    b.start,
                    b.end
                )
            })
            .collect::<Vec<_>>()
            .join(" ")
    }
}

/// Scrambles are drawn in batches of `first` (the first batch) growing
/// tenfold up to `max`, stopping once ENOUGH of them match or beat the
/// region: a p-value is resolved only as finely as it needs to be
const ENOUGH: usize = 10;

/// Count, over adaptive batches of draws, how often `draw` gives a value
/// at least as extreme; returns (hits, draws)
fn adaptive(first: usize, max: usize, mut draw: impl FnMut() -> bool) -> (usize, usize) {
    let (mut hits, mut draws, mut target) = (0, 0, first.max(1));
    loop {
        while draws < target {
            if draw() {
                hits += 1;
            }
            draws += 1;
        }
        if hits >= ENOUGH || draws >= max {
            return (hits, draws);
        }
        target = (target * 10).min(max);
    }
}

/// Charge patterning of seq[start..=end] (1-based): `first` scrambles of
/// each kind, more (up to `max`) while the region still looks extreme
#[allow(clippy::too_many_arguments)]
pub fn pattern(
    seq: &[u8],
    start: usize,
    end: usize,
    window: usize,
    threshold: f64,
    rng: &mut Rng,
    first: usize,
    max: usize,
) -> ChargePattern {
    let q: Vec<i8> = seq[start - 1..end].iter().map(|&r| charge(r)).collect();
    let n = q.len().max(1) as f64;
    let fcr = q.iter().filter(|&&c| c != 0).count() as f64 / n;
    let ncpr = q.iter().map(|&c| c as f64).sum::<f64>() / n;
    let (n_blocks, alternations) = statistics(&q, window, threshold);
    let p = |(hits, draws): (usize, usize)| (hits + 1) as f64 / (draws + 1) as f64;
    // Full scramble
    let mut shuffled = q.clone();
    let mut null_sum = 0usize;
    let full = adaptive(first, max, || {
        rng.shuffle(&mut shuffled);
        let (b, _) = statistics(&shuffled, window, threshold);
        null_sum += b;
        b >= n_blocks
    });
    // Signs shuffled among the charged positions: blocks and sign changes
    // from the same draws, until both are resolved
    let charged: Vec<usize> = (0..q.len()).filter(|&i| q[i] != 0).collect();
    let mut signs: Vec<i8> = charged.iter().map(|&i| q[i]).collect();
    let mut resigned = q.clone();
    let (mut block_hits, mut alternation_hits, mut draws, mut target) =
        (0usize, 0usize, 0usize, first.max(1));
    loop {
        while draws < target {
            rng.shuffle(&mut signs);
            for (&i, &c) in charged.iter().zip(&signs) {
                resigned[i] = c;
            }
            let (b, a) = statistics(&resigned, window, threshold);
            block_hits += usize::from(b >= n_blocks);
            alternation_hits += usize::from(a >= alternations);
            draws += 1;
        }
        if block_hits.min(alternation_hits) >= ENOUGH || draws >= max {
            break;
        }
        target = (target * 10).min(max);
    }
    ChargePattern {
        start,
        end,
        fcr,
        ncpr,
        blocks: blocks(&q, window, threshold, start),
        alternations,
        blocks_p: p(full),
        blocks_null: null_sum as f64 / full.1.max(1) as f64,
        sign_blocks_p: p((block_hits, draws)),
        sign_alternation_p: p((alternation_hits, draws)),
        blocks_q: f64::NAN,
        arrangement_q: f64::NAN,
    }
}

/// Disordered regions: runs of disorder >= 0.5 at least `min_len` long,
/// bridging gaps shorter than `bridge`
pub fn disordered_regions(disorder: &[f64], min_len: usize, bridge: usize) -> Vec<(usize, usize)> {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for (i, &d) in disorder.iter().enumerate() {
        if d < 0.5 {
            continue;
        }
        let pos = i + 1;
        match runs.last_mut() {
            Some(r) if pos <= r.1 + bridge + 1 => r.1 = pos,
            _ => runs.push((pos, pos)),
        }
    }
    runs.into_iter()
        .filter(|r| r.1 - r.0 + 1 >= min_len)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn neutral(rng: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"SGTPNQSA"[rng.below(8)]).collect()
    }

    #[test]
    fn alternating_charge_blocks_are_found_and_scrambles_are_not() {
        let mut rng = Rng::new(3);
        // Blocks of 8 K/R then 8 D/E, separated by 15 neutral residues
        let mut seq = Vec::new();
        for k in 0..8 {
            seq.extend(neutral(&mut rng, 15));
            seq.extend(if k % 2 == 0 { b"KKRKKRKK" } else { b"EEDEEDEE" });
        }
        seq.extend(neutral(&mut rng, 15));
        let p = pattern(&seq, 1, seq.len(), 10, 0.5, &mut rng, 200, 20_000);
        assert_eq!(p.blocks.len(), 8, "{}", p.block_string());
        assert_eq!(p.alternations, 7);
        assert!(
            p.blocks_p <= 0.01 && p.sign_blocks_p <= 0.01 && p.sign_alternation_p <= 0.01,
            "{p:?}"
        );
        // The same residues scrambled: no pattern
        let mut scrambled = seq.clone();
        rng.shuffle(&mut scrambled);
        let p = pattern(
            &scrambled,
            1,
            scrambled.len(),
            10,
            0.5,
            &mut rng,
            200,
            20_000,
        );
        assert!(p.blocks_p > 0.01, "{p:?}");
    }
}
