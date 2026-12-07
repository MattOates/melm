//! Assigning ELM classes to sequences, filtering, scoring and masking.
//! Mirrors lib/ELM.pm and lib/ELM/AminoAcids.pm in the Perl melm.

use crate::library::{ElmClass, Library};
use regex_automata::{
    hybrid::{dfa, regex::Cache, regex::Regex},
    nfa::thompson,
    util::syntax,
    Input,
};

/// Compile an ELM regex. Sequences are ASCII, so match bytes without
/// Unicode: the lazy DFA this builds is several times faster on ELM's
/// patterns (lots of `[^X]` and `.{m,n}`) than a general purpose regex.
pub fn compile(pattern: &str) -> Result<Regex, String> {
    Regex::builder()
        .syntax(syntax::Config::new().unicode(false).utf8(false))
        .thompson(thompson::Config::new().utf8(false))
        .dfa(dfa::Config::new().cache_capacity(16 << 20))
        .build(pattern)
        .map_err(|e| e.to_string())
}

/// Options that decide which classes and matches are kept
#[derive(Debug, Default, Clone)]
pub struct Filters {
    pub kind: Option<String>,
    pub max_class_expect: Option<f64>,
    pub min_elm_complexity: Option<f64>,
    pub max_elm_probability: Option<f64>,
    pub logic_filter: bool,
    pub morf_filter: bool,
    pub disorder_filter: bool,
    pub go_filter: Option<String>,
    pub organism_filter: Option<String>,
}

/// One ELM match: class, 1-based inclusive start/end, matched text and scores
#[derive(Debug, Clone, PartialEq)]
pub struct Assignment {
    pub elm: String,
    pub start: usize,
    pub end: usize,
    pub seq: String,
    pub prob: f64,
    pub entropy: f64,
    pub entropy_rate: f64,
}

/// A class ready to match: compiled regex and its known false positive sequences
struct Prepared<'a> {
    name: &'a str,
    regex: Regex,
    false_positives: std::collections::HashSet<&'a str>,
}

/// The compiled classes, shared read-only between threads. Each thread
/// searches with its own `Caches` (the lazy DFAs' working state).
pub struct Assigner<'a> {
    classes: Vec<Prepared<'a>>,
    filters: Filters,
}

/// One thread's search state: a lazy DFA cache per class, kept warm across
/// all the sequences that thread handles
pub struct Caches(Vec<Cache>);

impl<'a> Assigner<'a> {
    /// Compile the regexes of every class passing the class level filters,
    /// in ELM identifier order.
    pub fn new(library: &'a Library, filters: Filters) -> Assigner<'a> {
        let mut classes = Vec::new();
        for (name, class) in &library.elms {
            if !class_passes(class, &filters, library.go_terms_version.is_some()) {
                continue;
            }
            let Some(pattern) = class.regex.as_deref() else {
                continue;
            };
            let regex = match compile(pattern) {
                Ok(regex) => regex,
                Err(e) => {
                    eprintln!(
                        "Skipping ELM class {name}: can't compile its regex /{pattern}/: {e}"
                    );
                    continue;
                }
            };
            let false_positives = if filters.logic_filter {
                class
                    .instances
                    .iter()
                    .filter(|i| i.logic == "FP" && !i.seq.is_empty())
                    .map(|i| i.seq.as_str())
                    .collect()
            } else {
                Default::default()
            };
            classes.push(Prepared {
                name,
                regex,
                false_positives,
            });
        }
        Assigner { classes, filters }
    }

    pub fn class_count(&self) -> usize {
        self.classes.len()
    }

    /// Fresh search state for one thread
    pub fn caches(&self) -> Caches {
        Caches(
            self.classes
                .iter()
                .map(|c| c.regex.create_cache())
                .collect(),
        )
    }

    /// All assignments for one sequence. `regions` are the ANCHOR (MoRF,
    /// disorder) regions when those filters are on.
    pub fn assign(
        &self,
        caches: &mut Caches,
        sequence: &str,
        regions: &Regions,
    ) -> Vec<Assignment> {
        self.assign_where(caches, sequence, regions, |_| true)
    }

    /// Assignments for one sequence from the named classes only (e.g. to
    /// re-test a few classes on many shuffles of a sequence)
    pub fn assign_only(
        &self,
        caches: &mut Caches,
        sequence: &str,
        regions: &Regions,
        classes: &std::collections::HashSet<&str>,
    ) -> Vec<Assignment> {
        self.assign_where(caches, sequence, regions, |name| classes.contains(name))
    }

    fn assign_where(
        &self,
        caches: &mut Caches,
        sequence: &str,
        regions: &Regions,
        wanted: impl Fn(&str) -> bool,
    ) -> Vec<Assignment> {
        let mut out = Vec::new();
        for (class, cache) in self.classes.iter().zip(caches.0.iter_mut()) {
            if !wanted(class.name) {
                continue;
            }
            for (start, end) in overlapping_matches(&class.regex, cache, sequence) {
                let text = String::from_utf8_lossy(&sequence.as_bytes()[start..end]);
                let text = text.as_ref();
                if class.false_positives.contains(text) {
                    continue;
                }
                let (prob, entropy, entropy_rate) = score(text);
                if let Some(max) = self.filters.max_elm_probability.filter(|m| *m != 0.0) {
                    if prob > max {
                        continue;
                    }
                }
                if let Some(min) = self.filters.min_elm_complexity.filter(|m| *m != 0.0) {
                    if entropy_rate < min {
                        continue;
                    }
                }
                let (s1, e1) = (start + 1, end);
                if self.filters.morf_filter && !any_overlap(s1, e1, &regions.morf) {
                    continue;
                }
                if self.filters.disorder_filter && !any_overlap(s1, e1, &regions.disorder) {
                    continue;
                }
                out.push(Assignment {
                    elm: class.name.to_string(),
                    start: s1,
                    end: e1,
                    seq: text.to_string(),
                    prob,
                    entropy,
                    entropy_rate,
                });
            }
        }
        out
    }
}

/// Predicted regions as 1-based inclusive (start, end) pairs
#[derive(Debug, Default, Clone)]
pub struct Regions {
    pub morf: Vec<(usize, usize)>,
    pub disorder: Vec<(usize, usize)>,
}

fn class_passes(class: &ElmClass, f: &Filters, have_go_data: bool) -> bool {
    // Options of 0 count as unset, as in the Perl version
    if let Some(max) = f.max_class_expect.filter(|m| *m != 0.0) {
        let probability = class
            .probability
            .as_deref()
            .and_then(|p| p.trim().parse::<f64>().ok())
            .unwrap_or(0.0);
        if probability >= max {
            return false;
        }
    }
    if let Some(kind) = f.kind.as_deref().filter(|k| !k.is_empty()) {
        if class.kind != kind {
            return false;
        }
    }
    if let Some(go) = f.go_filter.as_deref().filter(|g| !g.is_empty()) {
        if have_go_data && !class.go_terms.iter().any(|t| t.go_id == go) {
            return false;
        }
    }
    if let Some(organism) = f.organism_filter.as_deref().filter(|o| !o.is_empty()) {
        let organism = organism.to_lowercase();
        if !class
            .instances
            .iter()
            .any(|i| i.logic == "TP" && i.organism.to_lowercase().contains(&organism))
        {
            return false;
        }
    }
    true
}

/// Every match of `regex`, including overlapping ones: the leftmost-first
/// match at each start position, as found by searching again from one past
/// the previous match's start. `^`/`$` only match at the ends of the sequence.
pub fn overlapping_matches(
    regex: &Regex,
    cache: &mut Cache,
    sequence: &str,
) -> Vec<(usize, usize)> {
    let mut found = Vec::new();
    let mut from = 0;
    while from < sequence.len() {
        let input = Input::new(sequence.as_bytes()).range(from..);
        let m = match regex.try_search(cache, &input) {
            Ok(Some(m)) => m,
            Ok(None) => break,
            Err(e) => {
                eprintln!("Regex search failed: {e}");
                break;
            }
        };
        if m.end() > m.start() {
            found.push((m.start(), m.end()));
        }
        from = m.start() + 1;
    }
    found
}

/// True if [start, end] overlaps any of the regions (all 1-based inclusive)
pub fn any_overlap(start: usize, end: usize, regions: &[(usize, usize)]) -> bool {
    regions.iter().any(|&(s, e)| start <= e && s <= end)
}

/// Amino acid frequencies used for expectation scoring, from all eukaryotic
/// sequences in the SUPERFAMILY database. Ambiguity codes are the sum of the
/// residues they stand for, X is certain.
pub fn amino_prob(amino: char) -> Option<f64> {
    Some(match amino {
        'A' => 0.074253,
        'C' => 0.009697,
        'D' => 0.050147,
        'E' => 0.089011,
        'F' => 0.018359,
        'G' => 0.073955,
        'H' => 0.025784,
        'I' => 0.026977,
        'K' => 0.061170,
        'L' => 0.073093,
        'M' => 0.019150,
        'N' => 0.033851,
        'P' => 0.094297,
        'Q' => 0.056396,
        'R' => 0.063802,
        'S' => 0.104119,
        'T' => 0.059547,
        'V' => 0.045399,
        'W' => 0.006850,
        'Y' => 0.014141,
        'B' => 0.033851 + 0.050147,
        'Z' => 0.089011 + 0.056396,
        'J' => 0.026977 + 0.073093,
        'X' => 1.0,
        _ => return None,
    })
}

/// (probability, entropy, entropy rate) of a matched sequence: the product of
/// residue probabilities and the sum of their self information in bits.
/// Selenocysteine (U) and pyrrolysine (O) are skipped but count toward length.
pub fn score(sequence: &str) -> (f64, f64, f64) {
    let (mut prob, mut entropy) = (1.0_f64, 0.0_f64);
    for amino in sequence.chars() {
        if matches!(amino, 'U' | 'O' | 'u' | 'o') {
            continue;
        }
        let p = amino_prob(amino).unwrap_or_else(|| {
            eprintln!("Amino acid not found: {amino}");
            f64::from_bits(1) // smallest positive double, as in the Perl version
        });
        prob *= p;
        entropy += p * ((1.0 / p).ln() / 2.0_f64.ln());
    }
    let length = sequence.chars().count().max(1);
    (prob, entropy, entropy / length as f64)
}

/// Runs of residues to mask, as 1-based inclusive ranges. A residue is
/// motif rich if at least `threshold` ELMs cover it; `invert` selects the
/// residues that aren't (the default, masking motif free sequence).
pub fn collapse(
    length: usize,
    assignments: &[Assignment],
    threshold: u32,
    invert: bool,
) -> Vec<(usize, usize)> {
    let mut counts = vec![0u32; length];
    for a in assignments {
        for count in &mut counts[a.start - 1..a.end] {
            *count += 1;
        }
    }
    let mut ranges = Vec::new();
    let mut run_start = None;
    for (i, &count) in counts.iter().enumerate() {
        let flagged = (count >= threshold) != invert;
        match (flagged, run_start) {
            (true, None) => run_start = Some(i + 1),
            (false, Some(s)) => {
                ranges.push((s, i));
                run_start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = run_start {
        ranges.push((s, length));
    }
    ranges
}

/// Soft (lower case) or hard ('x') mask the given 1-based inclusive ranges
pub fn mask(sequence: &str, ranges: &[(usize, usize)], hard: bool) -> String {
    let mut chars: Vec<char> = sequence.chars().collect();
    for &(start, end) in ranges {
        for c in &mut chars[start - 1..end] {
            *c = if hard { 'x' } else { c.to_ascii_lowercase() };
        }
    }
    chars.into_iter().collect()
}

/// Format a number like Perl's default stringification (printf "%.15g")
pub fn perl_number(value: f64) -> String {
    if value == 0.0 {
        return "0".into();
    }
    if value.is_nan() {
        return "NaN".into();
    }
    if value.is_infinite() {
        return if value > 0.0 {
            "Inf".into()
        } else {
            "-Inf".into()
        };
    }
    const PRECISION: i32 = 15;
    let sci = format!("{:.*e}", (PRECISION - 1) as usize, value);
    let (mantissa, exponent) = sci.split_once('e').unwrap();
    let exponent: i32 = exponent.parse().unwrap();
    let trim = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if !(-4..PRECISION).contains(&exponent) {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", trim(mantissa), sign, exponent.abs())
    } else {
        trim(&format!(
            "{:.*}",
            (PRECISION - 1 - exponent) as usize,
            value
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_overlapping_matches() {
        let re = compile("P..P").unwrap();
        let mut cache = re.create_cache();
        assert_eq!(
            overlapping_matches(&re, &mut cache, "PPLPPLPP"),
            vec![(0, 4), (1, 5), (3, 7), (4, 8)]
        );
    }

    #[test]
    fn anchors_only_match_sequence_ends() {
        let re = compile("^M.K").unwrap();
        let mut cache = re.create_cache();
        assert_eq!(overlapping_matches(&re, &mut cache, "MAKMAK"), vec![(0, 3)]);
        let re = compile("[KR].$").unwrap();
        let mut cache = re.create_cache();
        assert_eq!(overlapping_matches(&re, &mut cache, "KAKA"), vec![(2, 4)]);
    }

    #[test]
    fn scores_like_perl() {
        let (p, e, r) = score("SDLDS");
        assert_eq!(perl_number(p), "1.99262547172219e-06");
        assert_eq!(perl_number(e), "1.388525913338");
        assert_eq!(perl_number(r), "0.277705182667601");
        assert_eq!(score("UU"), (1.0, 0.0, 0.0));
    }

    #[test]
    fn formats_numbers_like_perl() {
        assert_eq!(perl_number(0.001), "0.001");
        assert_eq!(perl_number(1.5e-5), "1.5e-05");
        assert_eq!(perl_number(12.0), "12");
        assert_eq!(perl_number(0.1 + 0.2), "0.3");
        assert_eq!(perl_number(1e20), "1e+20");
    }

    #[test]
    fn collapses_and_masks() {
        let a = |s, e| Assignment {
            elm: "X".into(),
            start: s,
            end: e,
            seq: String::new(),
            prob: 0.0,
            entropy: 0.0,
            entropy_rate: 0.0,
        };
        // PKKP: P..P over 1-4 and KK over 2-3 gives counts [1,2,2,1]
        let assigned = vec![a(1, 4), a(2, 3)];
        assert_eq!(collapse(4, &assigned, 1, true), vec![]);
        assert_eq!(collapse(4, &assigned, 2, true), vec![(1, 1), (4, 4)]);
        assert_eq!(collapse(4, &assigned, 2, false), vec![(2, 3)]);
        assert_eq!(mask("PKKP", &[(1, 1), (4, 4)], false), "pKKp");
        assert_eq!(mask("PKKP", &[(1, 1), (4, 4)], true), "xKKx");
    }
}
