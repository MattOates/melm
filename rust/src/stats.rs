//! Statistics for ELM matches that only need the sequence itself.
//!
//! - **Pattern probability**: the exact probability that an ELM class's
//!   pattern matches at a position of a random sequence with a given amino
//!   acid composition. ELM patterns have no unbounded repeats, so this is a
//!   finite dynamic program over the pattern's DFA. From it come expected
//!   counts (E-values) for a whole sequence.
//! - **Composition**: residue frequencies of a sequence or window, smoothed
//!   towards the global background, so the same machinery gives
//!   composition-aware (local) probabilities.
//! - **Shuffle p-values**: how often the class still matches when the
//!   window around a match is shuffled (composition preserved).
//! - **Complexity**: Wootton-Federhen complexity of a window, as used by SEG.

use crate::assign::amino_prob;
use regex_automata::{
    hybrid::dfa::{Cache as DfaCache, DFA},
    hybrid::regex::{Cache as RegexCache, Regex},
    nfa::thompson,
    util::{start, syntax},
    Anchored, Input,
};
use std::collections::HashMap;

/// The 20 standard amino acids, the alphabet random sequences are drawn from
pub const ALPHABET: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// A residue composition over `ALPHABET`, summing to 1
pub type Composition = [f64; 20];

/// melm's global background (eukaryotic SUPERFAMILY frequencies), renormalised
pub fn global_composition() -> Composition {
    let mut c = [0.0; 20];
    for (i, &a) in ALPHABET.iter().enumerate() {
        c[i] = amino_prob(a as char).unwrap_or(0.0);
    }
    normalise(c)
}

fn normalise(mut c: Composition) -> Composition {
    let total: f64 = c.iter().sum();
    if total > 0.0 {
        c.iter_mut().for_each(|x| *x /= total);
    }
    c
}

fn alphabet_index(residue: u8) -> Option<usize> {
    ALPHABET
        .iter()
        .position(|&a| a == residue.to_ascii_uppercase())
}

/// Composition of `residues`, with `pseudocount` residues' worth of `prior`
/// added so short windows don't give zero probabilities
pub fn composition(residues: &[u8], prior: &Composition, pseudocount: f64) -> Composition {
    let mut c = [0.0; 20];
    for &r in residues {
        if let Some(i) = alphabet_index(r) {
            c[i] += 1.0;
        }
    }
    for i in 0..20 {
        c[i] += pseudocount * prior[i];
    }
    normalise(c)
}

/// Probability of an ELM pattern matching at one position, for every number
/// of residues remaining from that position to the end of the sequence
#[derive(Debug, Clone)]
pub struct PositionProbabilities {
    /// match mass detected after consuming `k` residues (needs > k remaining)
    detected: Vec<f64>,
    /// mass that matches if the sequence ends after `k` residues (for `$`)
    at_end: Vec<f64>,
    /// probability with unlimited sequence remaining
    pub unlimited: f64,
}

impl PositionProbabilities {
    /// Probability of a match starting here when `remaining` residues are
    /// left (including this one)
    pub fn with_remaining(&self, remaining: usize) -> f64 {
        let detected: f64 = self.detected.iter().take(remaining).sum();
        detected + self.at_end.get(remaining).copied().unwrap_or(0.0)
    }
}

/// Expected number of matches in a sequence of `length` residues, from the
/// probabilities at its first residue and at every other residue
pub fn expected_matches(
    first: &PositionProbabilities,
    rest: &PositionProbabilities,
    length: usize,
) -> f64 {
    if length == 0 {
        return 0.0;
    }
    let mut expected = first.with_remaining(length);
    // Every position at least as far from the end as the pattern's longest
    // match has the unlimited probability
    let longest = rest.detected.len().max(rest.at_end.len());
    for remaining in 1..length {
        expected += if remaining > longest {
            rest.unlimited
        } else {
            rest.with_remaining(remaining)
        };
    }
    expected
}

/// An ELM pattern compiled for probability calculations and shuffling
pub struct PatternModel {
    dfa: DFA,
    regex: Regex,
}

/// Per-thread working state for a `PatternModel`
pub struct ModelCache {
    dfa: DfaCache,
    regex: RegexCache,
}

impl PatternModel {
    pub fn new(pattern: &str) -> Result<PatternModel, String> {
        let syntax = syntax::Config::new().unicode(false).utf8(false);
        let thompson = thompson::Config::new().utf8(false);
        let dfa = DFA::builder()
            .syntax(syntax)
            .thompson(thompson.clone())
            .configure(DFA::config().cache_capacity(16 << 20))
            .build(pattern)
            .map_err(|e| e.to_string())?;
        let regex = Regex::builder()
            .syntax(syntax)
            .thompson(thompson)
            .build(pattern)
            .map_err(|e| e.to_string())?;
        Ok(PatternModel { dfa, regex })
    }

    pub fn cache(&self) -> ModelCache {
        ModelCache {
            dfa: self.dfa.create_cache(),
            regex: self.regex.create_cache(),
        }
    }

    /// Match probabilities at a position, for a sequence drawn from
    /// `background`. `at_start` is whether the position is the first residue
    /// (only there can `^` match).
    pub fn position_probabilities(
        &self,
        cache: &mut ModelCache,
        background: &Composition,
        at_start: bool,
    ) -> PositionProbabilities {
        let config = start::Config::new()
            .anchored(Anchored::Yes)
            .look_behind(if at_start { None } else { Some(b'A') });
        let start = self
            .dfa
            .start_state(&mut cache.dfa, &config)
            .expect("start state");
        let mut detected = Vec::new();
        let mut at_end = Vec::new();
        let mut states = HashMap::from([(start, 1.0_f64)]);
        // DFA match states are reported one transition late: reading residue
        // k+1 into a match state means a match of length k was found.
        while !states.is_empty() && detected.len() < 10_000 {
            let mut end_mass = 0.0;
            let mut found = 0.0;
            let mut next = HashMap::with_capacity(states.len());
            for (&state, &mass) in &states {
                let eoi = self.dfa.next_eoi_state(&mut cache.dfa, state).expect("eoi");
                if eoi.is_match() {
                    end_mass += mass;
                }
                for (i, &residue) in ALPHABET.iter().enumerate() {
                    let p = mass * background[i];
                    if p == 0.0 {
                        continue;
                    }
                    let to = self
                        .dfa
                        .next_state(&mut cache.dfa, state, residue)
                        .expect("next");
                    if to.is_match() {
                        found += p;
                    } else if !to.is_dead() {
                        *next.entry(to).or_insert(0.0) += p;
                    }
                }
            }
            at_end.push(end_mass);
            detected.push(found);
            states = next;
        }
        let unlimited = detected.iter().sum();
        PositionProbabilities {
            detected,
            at_end,
            unlimited,
        }
    }

    /// Expected number of matches (overlapping, one per start position) in a
    /// sequence of `length` residues drawn from `background`
    pub fn expected_matches(
        &self,
        cache: &mut ModelCache,
        background: &Composition,
        length: usize,
    ) -> f64 {
        let first = self.position_probabilities(cache, background, true);
        let rest = self.position_probabilities(cache, background, false);
        expected_matches(&first, &rest, length)
    }

    /// Shuffle p-value: the fraction of `shuffles` in which the pattern
    /// still matches somewhere in `window` (a range of `sequence`) after the
    /// window's residues are shuffled, with add-one smoothing. The rest of
    /// the sequence is left in place so `^`/`$` keep their meaning.
    pub fn shuffle_pvalue(
        &self,
        cache: &mut ModelCache,
        sequence: &[u8],
        window: std::ops::Range<usize>,
        shuffles: u32,
        rng: &mut Rng,
    ) -> f64 {
        let mut haystack = sequence.to_vec();
        let mut hits = 0u32;
        for _ in 0..shuffles {
            rng.shuffle(&mut haystack[window.clone()]);
            let input = Input::new(&haystack[..]).range(window.clone());
            if let Ok(Some(_)) = self.regex.try_search(&mut cache.regex, &input) {
                hits += 1;
            }
        }
        (hits as f64 + 1.0) / (shuffles as f64 + 1.0)
    }
}

/// Wootton-Federhen complexity (as in SEG) of `residues`: the per-residue
/// log (base 20) of the number of sequences with the same composition.
/// 0 for a homopolymer, approaching 1 for maximally diverse sequence.
pub fn complexity(residues: &[u8]) -> f64 {
    let mut counts = [0usize; 20];
    let mut n = 0;
    for &r in residues {
        if let Some(i) = alphabet_index(r) {
            counts[i] += 1;
            n += 1;
        }
    }
    if n == 0 {
        return 0.0;
    }
    let ln_fact = |k: usize| (1..=k).map(|i| (i as f64).ln()).sum::<f64>();
    let ln_ways = ln_fact(n) - counts.iter().map(|&c| ln_fact(c)).sum::<f64>();
    ln_ways / (n as f64 * 20f64.ln())
}

/// Mean Wootton-Federhen complexity over windows of `window` residues
/// (stepping by 5), which unlike whole-region complexity doesn't depend on
/// the region's length. Folded domains are typically around 0.7 or more,
/// disordered low-complexity repeats well below.
pub fn windowed_complexity(residues: &[u8], window: usize) -> f64 {
    if residues.len() <= window {
        return complexity(residues);
    }
    let values: Vec<f64> = (0..=residues.len() - window)
        .step_by(5)
        .map(|i| complexity(&residues[i..i + window]))
        .collect();
    values.iter().sum::<f64>() / values.len() as f64
}

/// Small, fast, seedable PRNG (SplitMix64) so results are reproducible
/// Benjamini-Hochberg q-values: for each p-value, the smallest false
/// discovery rate at which it would be called. Order is kept.
pub fn benjamini_hochberg(p: &[f64]) -> Vec<f64> {
    benjamini_hochberg_over(p, p.len())
}

/// Benjamini-Hochberg q-values as if `tests` tests had been made (at least
/// p.len()), the rest with p = 1: for a fixed search space, so q-values
/// from a small run are on the same footing as from a large one
pub fn benjamini_hochberg_over(p: &[f64], tests: usize) -> Vec<f64> {
    // Ranks run over the observed p-values; the untested remainder of the
    // search space only enlarges m
    let m = tests.max(p.len());
    let mut order: Vec<usize> = (0..p.len()).collect();
    order.sort_by(|&a, &b| p[a].partial_cmp(&p[b]).unwrap());
    let mut q = vec![1.0; p.len()];
    let mut running = 1.0f64;
    for (rank, &i) in order.iter().enumerate().rev() {
        running = running.min(p[i] * m as f64 / (rank + 1) as f64);
        q[i] = running.min(1.0);
    }
    q
}

/// Upper tail P(X >= x) of a generalised Pareto fitted to the exceedances
/// of the top `tail` draws of a null (Knijnenburg et al. 2009, for
/// p-values beyond what permutations can count). Parameters by
/// probability-weighted moments (Hosking & Wallis 1987); `None` when there
/// are too few distinct exceedances to fit.
pub fn gpd_tail(null: &[f64], x: f64, tail: usize) -> Option<f64> {
    let n = null.len();
    if n < 2 * tail || tail < 10 {
        return None;
    }
    let mut sorted = null.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    // Threshold between the (tail+1)-th and tail-th largest draws
    let t = (sorted[n - tail - 1] + sorted[n - tail]) / 2.0;
    let y: Vec<f64> = sorted[n - tail..].iter().map(|v| v - t).collect();
    if x <= t {
        let above = sorted.iter().filter(|&&v| v >= x).count();
        return Some(above as f64 / n as f64);
    }
    let m = y.len() as f64;
    let a0 = y.iter().sum::<f64>() / m;
    let a1 = y
        .iter()
        .enumerate()
        .map(|(i, v)| (1.0 - (i as f64 + 1.0 - 0.35) / m) * v)
        .sum::<f64>()
        / m;
    if a0 - 2.0 * a1 <= 0.0 || a0 <= 0.0 {
        return None;
    }
    let k = a0 / (a0 - 2.0 * a1) - 2.0;
    let sigma = 2.0 * a0 * a1 / (a0 - 2.0 * a1);
    let z = x - t;
    let survival = if k.abs() < 1e-9 {
        (-z / sigma).exp()
    } else {
        let base = 1.0 - k * z / sigma;
        if base <= 0.0 {
            0.0
        } else {
            base.powf(1.0 / k)
        }
    };
    Some(tail as f64 / n as f64 * survival)
}

/// Upper tail P(X >= x) for an integer statistic past the reach of its
/// null draws, by geometric extrapolation. The survival function of a sum
/// of independent indicators is log-concave, so the chord of log S from
/// the median to the last well-sampled value (at least `min_count` draws
/// at or above it) has a slope no steeper than the true tail beyond it:
/// extending it gives an upper bound, a conservative p-value. Within the
/// well-sampled range the empirical tail is returned.
pub fn geometric_tail(null: &[f64], x: f64, min_count: usize) -> f64 {
    let n = null.len();
    if n == 0 {
        return 1.0;
    }
    let survival = |k: f64| null.iter().filter(|&&v| v >= k).count();
    let k = x.ceil();
    if survival(k) >= min_count {
        return survival(k) as f64 / n as f64;
    }
    // Last well-sampled value
    let mut last = k;
    while last > 0.0 && survival(last) < min_count {
        last -= 1.0;
    }
    let mut sorted = null.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median = sorted[n / 2].ceil();
    if last <= median {
        // No tail to speak of: fall back to the counting bound
        return (survival(k) + 1) as f64 / (n + 1) as f64;
    }
    let s_last = survival(last) as f64 / n as f64;
    let s_median = survival(median) as f64 / n as f64;
    let slope = (s_last.ln() - s_median.ln()) / (last - median);
    (s_last.ln() + slope * (k - last)).exp()
}

/// Upper tail P(X >= x) for a continuous statistic past the reach of its
/// null draws: the chord of ln S from the median to the `min_count`-th
/// largest draw, extended. For a log-concave null (sums, optima and
/// Gumbel-like maxima of scores) the chord is no steeper than the true
/// tail beyond it, so this is an upper bound: conservative. Within reach,
/// the counted (hits + 1) / (n + 1).
pub fn chord_tail(null: &[f64], x: f64, min_count: usize) -> f64 {
    let n = null.len();
    if n == 0 {
        return 1.0;
    }
    let hits = null.iter().filter(|&&v| v >= x).count();
    let counted = (hits + 1) as f64 / (n + 1) as f64;
    if hits >= min_count || n < 2 * min_count {
        return counted;
    }
    let mut sorted = null.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median = sorted[n / 2];
    let last = sorted[n - min_count];
    if last <= median {
        return counted;
    }
    let s_median = null.iter().filter(|&&v| v >= median).count() as f64 / n as f64;
    let s_last = null.iter().filter(|&&v| v >= last).count() as f64 / n as f64;
    let slope = (s_last.ln() - s_median.ln()) / (last - median);
    (s_last.ln() + slope * (x - last)).exp().min(1.0)
}

/// A permutation p-value: its value, the draws it took, and whether it was
/// extrapolated past them
#[derive(Debug, Clone, Copy)]
pub struct PermutationP {
    pub p: f64,
    pub draws: usize,
    pub extrapolated: bool,
}

/// Draws needed at or beyond the observed value before a p-value is
/// counted rather than extrapolated
pub const ENOUGH: usize = 10;

/// P(null >= observed) by adaptive permutation: `first` draws, then tenfold
/// more while fewer than ENOUGH reach the observed value, up to `max`;
/// beyond that extrapolated by `chord_tail`. For a statistic where lower is
/// more extreme, pass and return its negation from `draw`.
pub fn permutation_p(
    observed: f64,
    first: usize,
    max: usize,
    mut draw: impl FnMut() -> f64,
) -> PermutationP {
    let mut null: Vec<f64> = Vec::new();
    let mut target = first.max(1);
    loop {
        while null.len() < target {
            null.push(draw());
        }
        let hits = null.iter().filter(|&&v| v >= observed).count();
        if hits >= ENOUGH || null.len() >= max {
            let extrapolated = hits < ENOUGH;
            return PermutationP {
                p: if extrapolated {
                    chord_tail(&null, observed, ENOUGH)
                } else {
                    (hits + 1) as f64 / (null.len() + 1) as f64
                },
                draws: null.len(),
                extrapolated,
            };
        }
        target = (target * 10).min(max);
    }
}

/// Upper tail P(X >= x) for a count, from a negative binomial with the
/// null's mean and variance (Poisson when the variance does not exceed
/// the mean)
pub fn count_tail(null: &[f64], x: f64) -> f64 {
    let n = null.len().max(1) as f64;
    let mean = null.iter().sum::<f64>() / n;
    let var = null.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
    let k = x.ceil().max(0.0) as usize;
    if k == 0 {
        return 1.0;
    }
    // P(X <= k-1) by summing the probability mass
    let mut cdf = 0.0;
    if var <= mean * 1.0001 || mean <= 0.0 {
        // Poisson
        let mut pmf = (-mean).exp();
        for j in 0..k {
            cdf += pmf;
            pmf *= mean / (j + 1) as f64;
        }
    } else {
        // Negative binomial with size r and success probability p:
        // mean = r(1-p)/p, var = mean/p
        let p = mean / var;
        let r = mean * p / (1.0 - p);
        let mut pmf = p.powf(r);
        for j in 0..k {
            cdf += pmf;
            pmf *= (j as f64 + r) / (j + 1) as f64 * (1.0 - p);
        }
    }
    (1.0 - cdf).max(0.0)
}

/// One test's significance: its p-value, and over a run, its E-value and
/// Benjamini-Hochberg q-value within its family of tests
#[derive(Debug, Clone, Copy)]
pub struct Sig {
    pub p: f64,
    pub e: f64,
    pub q: f64,
}

impl Sig {
    pub fn new(p: f64) -> Sig {
        Sig {
            p,
            e: f64::NAN,
            q: f64::NAN,
        }
    }

    /// Called at false discovery rate `fdr` (false until q is assigned)
    pub fn called(&self, fdr: f64) -> bool {
        self.q <= fdr
    }
}

impl Default for Sig {
    fn default() -> Sig {
        Sig::new(1.0)
    }
}

/// Assign E- and q-values to one family of tests made over `sequences`
/// sequences. Without a search space, E = p x the family's tests in the
/// run. With one (`search_space` sequences, as HMMER's -Z), the family's
/// tests are scaled to it, tests x Z / sequences, so a small run's values
/// are on the scale of the full search; Benjamini-Hochberg counts the
/// untested remainder as p = 1. Returns the effective number of tests.
pub fn assign_family(sigs: &mut [&mut Sig], sequences: usize, search_space: Option<usize>) -> f64 {
    let tests = sigs.len();
    if tests == 0 {
        return 0.0;
    }
    let scaled = match search_space {
        Some(z) if sequences > 0 => tests as f64 * z as f64 / sequences as f64,
        _ => tests as f64,
    };
    let p: Vec<f64> = sigs.iter().map(|s| s.p).collect();
    let q = benjamini_hochberg_over(&p, scaled.ceil().max(tests as f64) as usize);
    for (s, q) in sigs.iter_mut().zip(q) {
        s.e = s.p * scaled;
        s.q = q;
    }
    scaled
}

pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in 0..n
    pub fn below(&mut self, n: usize) -> usize {
        ((self.next_u64() as u128 * n as u128) >> 64) as usize
    }
    /// Fisher-Yates shuffle
    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            items.swap(i, self.below(i + 1));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn uniform() -> Composition {
        [0.05; 20]
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-12 * a.abs().max(b.abs()).max(1e-300)
    }

    #[test]
    fn fixed_length_pattern_probability() {
        // P..P: probability is P(P)^2 once at least 4 residues remain
        let model = PatternModel::new("P..P").unwrap();
        let mut cache = model.cache();
        let probs = model.position_probabilities(&mut cache, &uniform(), false);
        assert!(close(probs.unlimited, 0.05 * 0.05));
        assert!(close(probs.with_remaining(4), 0.05 * 0.05));
        assert_eq!(probs.with_remaining(3), 0.0);
    }

    #[test]
    fn classes_and_alternation_sum_their_strings() {
        let model = PatternModel::new("[KR]|AA").unwrap();
        let mut cache = model.cache();
        let p = model
            .position_probabilities(&mut cache, &uniform(), false)
            .unlimited;
        // K or R (0.1), or A then A (0.0025)
        assert!(close(p, 0.1 + 0.05 * 0.05));
    }

    #[test]
    fn variable_gaps_count_each_start_once() {
        // K.{0,2}R matches if R is 1, 2 or 3 after K: 1 - (1-q)^3 given K
        let model = PatternModel::new("K.{0,2}R").unwrap();
        let mut cache = model.cache();
        let p = model
            .position_probabilities(&mut cache, &uniform(), false)
            .unlimited;
        assert!(close(p, 0.05 * (1.0 - 0.95f64.powi(3))));
    }

    #[test]
    fn anchors() {
        let model = PatternModel::new("^M").unwrap();
        let mut cache = model.cache();
        assert!(close(
            model
                .position_probabilities(&mut cache, &uniform(), true)
                .unlimited,
            0.05
        ));
        assert_eq!(
            model
                .position_probabilities(&mut cache, &uniform(), false)
                .unlimited,
            0.0
        );

        let model = PatternModel::new("[KR].$").unwrap();
        let mut cache = model.cache();
        let probs = model.position_probabilities(&mut cache, &uniform(), false);
        assert!(close(probs.with_remaining(2), 0.1));
        assert_eq!(probs.with_remaining(3), 0.0);
        assert_eq!(probs.unlimited, 0.0);
    }

    #[test]
    fn expected_matches_sum_positions() {
        let model = PatternModel::new("P..P").unwrap();
        let mut cache = model.cache();
        // 7 start positions in a 10 residue sequence can fit P..P
        assert!(close(
            model.expected_matches(&mut cache, &uniform(), 10),
            7.0 * 0.0025
        ));
        let model = PatternModel::new("[KR].$").unwrap();
        let mut cache = model.cache();
        assert!(close(
            model.expected_matches(&mut cache, &uniform(), 10),
            0.1
        ));
    }

    #[test]
    fn matches_a_simulation() {
        // Monte Carlo check of a pattern like ELM's, under a skewed composition
        let pattern = "[ST].{0,2}[^P][DE]";
        let model = PatternModel::new(pattern).unwrap();
        let mut cache = model.cache();
        let mut bg = uniform();
        bg[15] = 0.2; // S
        let bg = normalise(bg);
        let exact = model
            .position_probabilities(&mut cache, &bg, false)
            .unlimited;
        let re = crate::assign::compile(&format!("^(?:{pattern})")).unwrap();
        let mut rc = re.create_cache();
        let mut rng = Rng::new(7);
        let draw = |rng: &mut Rng| {
            let u = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
            let mut acc = 0.0;
            for (i, p) in bg.iter().enumerate() {
                acc += p;
                if u < acc {
                    return ALPHABET[i];
                }
            }
            ALPHABET[19]
        };
        let trials = 200_000;
        let mut hits = 0;
        for _ in 0..trials {
            let s: Vec<u8> = (0..10).map(|_| draw(&mut rng)).collect();
            if re
                .try_search(&mut rc, &Input::new(&s[..]))
                .unwrap()
                .is_some()
            {
                hits += 1;
            }
        }
        let simulated = hits as f64 / trials as f64;
        let se = (exact * (1.0 - exact) / trials as f64).sqrt();
        assert!(
            (simulated - exact).abs() < 5.0 * se,
            "exact {exact} simulated {simulated}"
        );
    }

    #[test]
    fn composition_and_complexity() {
        let c = composition(b"PPPP", &uniform(), 0.0);
        assert!(close(c[12], 1.0));
        let c = composition(b"PPPP", &uniform(), 4.0);
        assert!(close(c[12], (4.0 + 0.2) / 8.0));
        assert_eq!(complexity(b"PPPPPPPP"), 0.0);
        assert!(complexity(b"ACDEFGHIKL") > complexity(b"AAAAAKKKKK"));
    }

    #[test]
    fn shuffling_keeps_composition_and_anchors() {
        let model = PatternModel::new("^MK").unwrap();
        let mut cache = model.cache();
        let mut rng = Rng::new(1);
        // Window away from the start: ^ can never match, p = 1/(n+1)
        let p = model.shuffle_pvalue(&mut cache, b"AAAAMKAAAA", 3..8, 99, &mut rng);
        assert!(close(p, 0.01));
        let model = PatternModel::new("PP").unwrap();
        let mut cache = model.cache();
        // All P window: every shuffle matches
        let p = model.shuffle_pvalue(&mut cache, b"AAPPPPAA", 2..6, 99, &mut rng);
        assert!(close(p, 1.0));
    }

    #[test]
    fn benjamini_hochberg_matches_hand_calculation() {
        // Sorted p 0.01, 0.02, 0.03, 0.5 with m = 4: raw 0.04, 0.04, 0.04, 0.5
        let q = benjamini_hochberg(&[0.5, 0.01, 0.03, 0.02]);
        let expect = [0.5, 0.04, 0.04, 0.04];
        for (a, b) in q.iter().zip(expect) {
            assert!((a - b).abs() < 1e-12, "{q:?}");
        }
        assert!(benjamini_hochberg(&[]).is_empty());
        // Over a search space of 8: q doubles
        let q = benjamini_hochberg_over(&[0.5, 0.01, 0.03, 0.02], 8);
        assert!((q[1] - 0.08).abs() < 1e-12, "{q:?}");
    }

    #[test]
    fn tail_estimates_match_known_distributions() {
        let mut rng = Rng::new(17);
        // Exponential(1): P(X >= 8) = exp(-8)
        // Exponential(1), fitted on the top 1,000 of 100,000 draws and read
        // off well past them: P(X >= 14) = exp(-14), about 8e-7
        let null: Vec<f64> = (0..100_000)
            .map(|_| -(1.0 - (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64).ln())
            .collect();
        let p = gpd_tail(&null, 14.0, 1000).unwrap();
        assert!(
            (p.ln() - (-14.0f64)).abs() < 1.5,
            "{p} vs {}",
            (-14.0f64).exp()
        );
        // Poisson(3) counts: P(X >= 12) is about 7.1e-5
        let null: Vec<f64> = (0..20_000)
            .map(|_| {
                // count of uniform events: sum of 300 Bernoulli(0.01)
                (0..300).filter(|_| rng.below(100) == 0).count() as f64
            })
            .collect();
        let p = count_tail(&null, 12.0);
        assert!(p > 2e-5 && p < 2e-4, "{p}");
        // The geometric bound on the same counts: above the true tail
        // (Binomial(300, 0.01) >= 12 is about 6.4e-5), and not wildly so
        let p = geometric_tail(&null, 12.0, 10);
        assert!(p > 6.4e-5 && p < 6.4e-3, "{p}");
    }

    #[test]
    fn chord_tail_bounds_log_concave_tails() {
        let mut rng = Rng::new(23);
        let uniform = |rng: &mut Rng| (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
        // Gumbel(0, 1): P(X >= x) = 1 - exp(-exp(-x))
        let null: Vec<f64> = (0..10_000)
            .map(|_| -(-uniform(&mut rng).ln()).ln())
            .collect();
        for x in [9.0f64, 12.0, 15.0] {
            let truth = 1.0 - (-(-x).exp()).exp();
            let p = chord_tail(&null, x, 10);
            assert!(p >= truth && p < truth * 1e4, "x {x}: {p} vs {truth}");
        }
        // Normal: a much lighter tail, so the bound is loose but holds
        let normal: Vec<f64> = (0..10_000)
            .map(|_| {
                (-2.0 * uniform(&mut rng).max(1e-300).ln()).sqrt()
                    * (2.0 * std::f64::consts::PI * uniform(&mut rng)).cos()
            })
            .collect();
        let p = chord_tail(&normal, 6.0, 10);
        assert!((1e-9..1e-3).contains(&p), "{p}");
        // Adaptive: an observed value inside the null is counted
        let mut i = 0;
        let r = permutation_p(0.5, 100, 10_000, || {
            i += 1;
            uniform(&mut rng)
        });
        assert!(
            !r.extrapolated && (r.p - 0.5).abs() < 0.1 && r.draws == 100,
            "{r:?}"
        );
    }
}
