//! Prototype: cassettes and landing strips, per protein and per cassette.
//!
//!   melm-cassettes PROTEINS.fasta [--library LIB.json] [--disorder SCORES.tsv]
//!                  [--shuffles N] [--threshold Z] [--tsv DIR] [--json DIR]
//!                  [--include-ordered]
//!
//! For each protein:
//! 1. Disorder per residue: FoldIndex, or imported scores (--disorder, a TSV
//!    of protein, 1-based position, score 0-1; at least 0.5 = disordered).
//! 2. Repeat regions from the composition-corrected periodogram (EDSSMat62),
//!    thresholded from block shuffles of the input (or --threshold).
//! 3. Each region is classed as coiled-coil-like (hydrophobic heptad a/d
//!    positions), a disordered cassette, or structured (skipped unless
//!    --include-ordered). Cassettes are cut into units by wraparound
//!    alignment, and each ELM class with sites in them is placed in the unit:
//!    periodic, degenerate, unit-specific or scattered, with occupancy, phase
//!    coherence (alignment and modulo), spacing and conservation, plus a text
//!    cartoon of the aligned units. Coiled coils report the heptad position
//!    of modification (MOD_) sites.
//! 4. Clusters of one ELM class (landing strips), calibrated on block
//!    shuffles, related to the cassettes (inside one and in phase, a strip
//!    with no sequence repeat, or partly inside), with spacing against the
//!    period, and co-clustering of classes split into shared versus distinct
//!    sites.

use melm::assign::{Assigner, Filters, Regions};
use melm::cassettes::{self, AlignSettings, MotifInCassette, MotifKind, UnitTypes};
use melm::clusters::{best_cluster, sites, Cluster, Site};
use melm::library::{default_library_path, Library};
use melm::repeats::{self, block_shuffle, periodogram, Matrix, Settings};
use melm::stats::{self, PatternModel, Rng};
use melm::{disorder, fasta};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const TOLERANCE: f64 = 0.15;
const HARMONIC_RATIO: f32 = 0.8;
const MIN_Z: f32 = 4.0;
const BLOCK: usize = 40;
const MAX_SPAN: usize = 1500;
const MIN_CLUSTER_SITES: usize = 3;
const CLUSTER_P: f64 = 0.05;
const CLUSTER_SCORE: f64 = 2.0;
const COILED_COIL: f64 = 0.25;
const DISORDERED: f64 = 0.5;
/// Folded repeat domains have windowed complexity of about 0.7 or more;
/// below this a region counts as disordered whatever FoldIndex says (a
/// heuristic: FoldIndex misjudges uncharged low-complexity sequence)
const FOLDED_COMPLEXITY: f64 = 0.66;
const HEPTAD_WINDOW: usize = 35;
const MIN_COILED_COIL: usize = 21;
/// Cassettes whose unit profiles are at least this similar (and whose
/// periods are within 25%) are the same family
const FAMILY_SIMILARITY: f64 = 0.5;
/// Unit subtypes are reported at this permutation p-value
const SUBTYPE_P: f64 = 0.01;
/// Width of the architecture schematic in characters
const SCHEMATIC_WIDTH: usize = 100;

struct Options {
    library: std::path::PathBuf,
    disorder: Option<String>,
    shuffles: u32,
    threshold: Option<f32>,
    tsv: Option<String>,
    json: Option<String>,
    include_ordered: bool,
    /// Report repeats that carry no ELM motif too
    all_repeats: bool,
    input: String,
}

fn parse_args() -> Options {
    let args: Vec<String> = std::env::args().collect();
    let mut o = Options {
        library: default_library_path(),
        disorder: None,
        shuffles: 49,
        threshold: None,
        tsv: None,
        json: None,
        include_ordered: false,
        all_repeats: false,
        input: String::new(),
    };
    let mut i = 1;
    while i < args.len() {
        let value = |i: usize| args.get(i + 1).cloned().unwrap_or_default();
        match args[i].as_str() {
            "--library" => {
                o.library = value(i).into();
                i += 1;
            }
            "--disorder" => {
                o.disorder = Some(value(i));
                i += 1;
            }
            "--shuffles" => {
                o.shuffles = value(i).parse().expect("--shuffles N");
                i += 1;
            }
            "--threshold" => {
                o.threshold = Some(value(i).parse().expect("--threshold Z"));
                i += 1;
            }
            "--tsv" => {
                o.tsv = Some(value(i));
                i += 1;
            }
            "--json" => {
                o.json = Some(value(i));
                i += 1;
            }
            "--include-ordered" => o.include_ordered = true,
            "--all-repeats" => o.all_repeats = true,
            other => o.input = other.to_string(),
        }
        i += 1;
    }
    if o.input.is_empty() {
        eprintln!("usage: melm-cassettes PROTEINS.fasta [--library FILE] [--disorder SCORES.tsv] [--shuffles N] [--threshold Z] [--tsv DIR] [--json DIR] [--include-ordered]");
        std::process::exit(2);
    }
    o
}

#[derive(Clone, Copy, PartialEq)]
enum CassetteKind {
    CoiledCoil,
    Disordered,
    Structured,
}

impl CassetteKind {
    fn label(self) -> &'static str {
        match self {
            CassetteKind::CoiledCoil => "coiled-coil-like",
            CassetteKind::Disordered => "disordered cassette",
            CassetteKind::Structured => "structured repeat (skipped)",
        }
    }
}

struct CassetteReport {
    id: String,
    start: usize,
    end: usize,
    period: usize,
    max_z: f32,
    disorder: f64,
    complexity: f64,
    heptad: f64,
    kind: CassetteKind,
    alignment: Option<cassettes::Alignment>,
    motifs: Vec<(MotifInCassette, f64)>, // with expected sites in the cassette
    heptad_sites: Vec<(String, usize, char, String)>, // MOD class, position, heptad letter, site
    cartoon: String,
    /// Family letter and occurrence, e.g. A2 for the second cassette of family A
    label: String,
    /// Carries ELM motifs (in phase with the unit, or beyond chance)
    elm_bearing: bool,
    /// Given the full cassette analysis (ELM-bearing, or --all-repeats)
    analysed: bool,
    /// The unit is made of sub-units in a regular pattern of subtypes
    composite: Option<Composite>,
    /// Unit subtypes (significant or not), in an irregular order if `composite` is None
    types: Option<UnitTypes>,
}

/// A unit made of `parts` sub-units of `sub_period` with regular subtypes
struct Composite {
    sub_period: usize,
    parts: usize,
    pattern: String,
    p: f64,
    /// How it was found: the cassette grown from the sub-period, or the
    /// periodogram's period realigned at a fraction
    grown: bool,
}

impl CassetteReport {
    /// A repeat detected outside folded domains that carries no ELM class
    /// in phase with its unit
    fn plain(&self) -> bool {
        !self.analysed && self.kind != CassetteKind::Structured
    }

    fn class(&self) -> &'static str {
        if self.analysed && self.elm_bearing {
            "ELM cassette"
        } else if self.analysed {
            "repeat (analysed with --all-repeats)"
        } else if self.plain() {
            "plain repeat"
        } else {
            "structured repeat"
        }
    }

    /// Significant subtypes in an irregular order (AAABABAABB)
    fn mixed(&self) -> Option<&UnitTypes> {
        self.types
            .as_ref()
            .filter(|t| t.p <= SUBTYPE_P && t.regular.is_none() && self.composite.is_none())
    }
}

struct CoiledCoilReport {
    start: usize,
    end: usize,
    score: f64,
    disorder: f64,
    complexity: f64,
    sites: Vec<(String, usize, char, String)>,
    clusters: Vec<String>,
}

struct ClusterReport {
    class: String,
    cluster: Cluster,
    sites: Vec<Site>,
    p_block: f64,
    disorder: f64,
    relation: String,
    cassette: Option<String>,
    spacing_periods: Option<f64>,
}

struct ProteinReport {
    name: String,
    accession: String,
    length: usize,
    disorder: f64,
    cassettes: Vec<CassetteReport>,
    coiled_coils: Vec<CoiledCoilReport>,
    clusters: Vec<ClusterReport>,
    coclusters: Vec<(String, String, usize, usize, f64, &'static str)>,
    /// Per-residue disorder probability
    disorder_track: Vec<f64>,
    /// Profile similarity between aligned cassettes (indices into cassettes)
    similarities: Vec<(usize, usize, f64)>,
    /// A subtype of a mixed cassette like another cassette: (cassette,
    /// subtype, other cassette, similarity)
    subtype_matches: Vec<(usize, usize, usize, f64)>,
    /// Homopolymer and short degenerate repeats: periodic sequence with no
    /// unit for motifs to repeat in, kept out of the cassette analysis
    tracts: Vec<Tract>,
}

struct Tract {
    start: usize,
    end: usize,
    /// Residues the tract is made of, commonest first
    residues: String,
}

impl Tract {
    fn name(&self) -> String {
        let len = self.end - self.start + 1;
        if self.residues.len() == 1 {
            format!("poly{}{}", self.residues, len)
        } else {
            format!("{}-rich{}", self.residues, len)
        }
    }
}

/// A repeat region that is really a low-complexity tract: a period of 2-3,
/// or one residue making up half of it. Trimmed to its main residues (each
/// at least a fifth of the region), since the periodogram's windows carry
/// the region into the flanks.
fn low_complexity(start: usize, residues: &[u8], period: usize) -> Option<Tract> {
    let mut counts: HashMap<u8, usize> = HashMap::new();
    for &r in residues {
        *counts.entry(r.to_ascii_uppercase()).or_default() += 1;
    }
    let mut ranked: Vec<(u8, usize)> = counts.into_iter().collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let n = residues.len() as f64;
    if period > 3 && (ranked[0].1 as f64) < 0.5 * n {
        return None;
    }
    let main: Vec<u8> = ranked
        .iter()
        .enumerate()
        .filter(|(k, r)| *k == 0 || r.1 as f64 >= 0.2 * n)
        .take(3)
        .map(|(_, r)| r.0)
        .collect();
    let first = residues
        .iter()
        .position(|r| main.contains(&r.to_ascii_uppercase()))?;
    let last = residues
        .iter()
        .rposition(|r| main.contains(&r.to_ascii_uppercase()))?;
    Some(Tract {
        start: start + first,
        end: start + last,
        residues: String::from_utf8(main).unwrap(),
    })
}

/// How a mixture's subtypes are arranged: in contiguous blocks (a run per
/// subtype, give or take one, like adjacent sub-cassettes) or interleaved
fn arrangement(pattern: &str) -> &'static str {
    let letters: Vec<char> = pattern.chars().filter(|&c| c != '.').collect();
    let runs = 1 + letters.windows(2).filter(|w| w[0] != w[1]).count();
    let types = {
        let mut t = letters.clone();
        t.sort_unstable();
        t.dedup();
        t.len()
    };
    if runs <= types + 1 {
        "in blocks"
    } else {
        "interleaved"
    }
}

/// A pattern of unit subtypes, shortened for display
fn short(pattern: &str) -> String {
    if pattern.len() > 24 {
        format!("{}...", &pattern[..24])
    } else {
        pattern.to_string()
    }
}

fn main() {
    let o = parse_args();
    let library = Library::load(&o.library)
        .expect("library")
        .expect("library exists");
    let records = fasta::read(&o.input).expect("proteins");
    let imported = o
        .disorder
        .as_deref()
        .map(|p| disorder::read_scores(p).expect("disorder scores"));
    let matrix = Matrix::edssmat62();
    let settings = Settings::default();
    let assigner = Assigner::new(&library, Filters::default());
    let models: HashMap<&str, PatternModel> = library
        .elms
        .iter()
        .filter_map(|(n, c)| Some((n.as_str(), PatternModel::new(c.regex.as_deref()?).ok()?)))
        .collect();
    let global = stats::global_composition();

    // Periodicity and heptad thresholds from block shuffles of the input
    // Up to 10 shuffles per protein, fewer for large inputs (about 5 million
    // shuffled residues in all), in parallel with a seed per protein
    let total: usize = records.iter().map(|r| r.sequence.len()).sum();
    let shuffles = (5_000_000 / total.max(1)).clamp(1, 10);
    let next = AtomicUsize::new(0);
    let nulls = Mutex::new((Vec::new(), Vec::new()));
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let (mut null, mut heptad_null) = (Vec::new(), Vec::new());
                loop {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    let Some(r) = records.get(k) else { break };
                    let mut rng = Rng::new(20261206 ^ (k as u64).wrapping_mul(0x9E37_79B9));
                    for _ in 0..shuffles {
                        let s = block_shuffle(r.sequence.as_bytes(), BLOCK, &mut rng);
                        if o.threshold.is_none() {
                            null.extend(
                                periodogram(&s, &matrix, &settings)
                                    .best(TOLERANCE, HARMONIC_RATIO, MIN_Z)
                                    .iter()
                                    .map(|b| b.1),
                            );
                        }
                        heptad_null.extend(cassettes::heptad_windows(&s, HEPTAD_WINDOW));
                    }
                }
                let mut n = nulls.lock().unwrap();
                n.0.extend(null);
                n.1.extend(heptad_null);
            });
        }
    });
    let (null, mut heptad_null) = nulls.into_inner().unwrap();
    let quantile = |v: &mut Vec<f64>, q: f64| {
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v.get(((v.len() as f64 - 1.0) * q) as usize)
            .copied()
            .unwrap_or(f64::INFINITY)
    };
    let threshold = o.threshold.unwrap_or_else(|| {
        let mut n: Vec<f64> = null.iter().map(|&x| x as f64).collect();
        quantile(&mut n, 0.999) as f32
    });
    let heptad_threshold = quantile(&mut heptad_null, 0.999).max(COILED_COIL);
    eprintln!(
        "Periodicity threshold z = {threshold:.2}; heptad threshold {heptad_threshold:.2}; disorder from {}",
        if imported.is_some() { "imported scores" } else { "FoldIndex" }
    );

    let next = AtomicUsize::new(0);
    let reports = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let mut caches = assigner.caches();
                let mut model_caches: HashMap<String, stats::ModelCache> = HashMap::new();
                loop {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    let Some(record) = records.get(k) else { break };
                    let report = analyse(
                        record,
                        &o,
                        &library,
                        &assigner,
                        &mut caches,
                        &models,
                        &mut model_caches,
                        &global,
                        &matrix,
                        &settings,
                        threshold,
                        heptad_threshold,
                        imported.as_ref(),
                    );
                    reports.lock().unwrap().push((k, report));
                }
            });
        }
    });
    let mut reports = reports.into_inner().unwrap();
    reports.sort_by_key(|r| r.0);
    for (_, r) in &reports {
        print!("{}", render(r));
    }
    if let Some(dir) = &o.tsv {
        write_tsv(dir, reports.iter().map(|r| &r.1)).expect("tsv");
    }
    if let Some(dir) = &o.json {
        write_json(dir, &records, reports.iter().map(|r| &r.1)).expect("json");
    }
}

#[allow(clippy::too_many_arguments)]
fn analyse(
    record: &fasta::Record,
    o: &Options,
    library: &Library,
    assigner: &Assigner,
    caches: &mut melm::assign::Caches,
    models: &HashMap<&str, PatternModel>,
    model_caches: &mut HashMap<String, stats::ModelCache>,
    global: &stats::Composition,
    matrix: &Matrix,
    settings: &Settings,
    threshold: f32,
    heptad_threshold: f64,
    imported: Option<&HashMap<String, Vec<(usize, f64)>>>,
) -> ProteinReport {
    let seq = record.sequence.as_bytes();
    let len = seq.len();
    let accession = record
        .id
        .split('|')
        .nth(1)
        .unwrap_or(&record.id)
        .to_string();
    let name = record
        .id
        .split('|')
        .nth(2)
        .unwrap_or(&record.id)
        .to_string();
    let fallback = disorder::foldindex_disorder(seq);
    let dis = match imported.and_then(|m| {
        m.get(&record.id)
            .or_else(|| m.get(&accession))
            .or_else(|| m.get(&name))
    }) {
        Some(scores) => disorder::from_scores(scores, &fallback),
        None => fallback,
    };
    let mut report = ProteinReport {
        name: name.clone(),
        accession: accession.clone(),
        length: len,
        disorder: if len > 0 {
            disorder::fraction_disordered(&dis, 1, len)
        } else {
            0.0
        },
        cassettes: Vec::new(),
        coiled_coils: Vec::new(),
        clusters: Vec::new(),
        coclusters: Vec::new(),
        disorder_track: Vec::new(),
        similarities: Vec::new(),
        subtype_matches: Vec::new(),
        tracts: Vec::new(),
    };
    if len == 0 {
        return report;
    }

    // ELM sites by class, and each class's expected matches per position
    let mut by_class: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
    for a in assigner.assign(caches, &record.sequence, &Regions::default()) {
        by_class.entry(a.elm).or_default().push((a.start, a.end));
    }
    let site_spans: HashMap<String, Vec<(usize, usize)>> = by_class
        .iter()
        .map(|(c, m)| {
            (
                c.clone(),
                sites(m).iter().map(|s| (s.start, s.end)).collect(),
            )
        })
        .collect();
    let composition = stats::composition(seq, global, 20.0);
    let mut cumulative: HashMap<String, std::rc::Rc<Vec<f64>>> = HashMap::new();
    let mut cumulative_for =
        |class: &str, cache: &mut HashMap<String, stats::ModelCache>| -> std::rc::Rc<Vec<f64>> {
            cumulative
                .entry(class.to_string())
                .or_insert_with(|| {
                    let model = &models[class];
                    let mc = cache
                        .entry(class.to_string())
                        .or_insert_with(|| model.cache());
                    let first = model.position_probabilities(mc, &composition, true);
                    let rest = model.position_probabilities(mc, &composition, false);
                    let mut c = vec![0.0];
                    for i in 0..len {
                        let p = if i == 0 {
                            first.with_remaining(len)
                        } else {
                            rest.with_remaining(len - i)
                        };
                        c.push(c[i] + p);
                    }
                    std::rc::Rc::new(c)
                })
                .clone()
        };

    // Coiled-coil-like segments, with modification sites by heptad position
    let heptad_sites = |start: usize, end: usize, register: usize| {
        let mut out = Vec::new();
        for (class, spans) in &site_spans {
            if !class.starts_with("MOD_") {
                continue;
            }
            for &(s, e) in spans.iter().filter(|(s, _)| *s >= start && *s <= end) {
                out.push((
                    class.clone(),
                    s,
                    cassettes::heptad_position(s - start, register),
                    record.sequence[s - 1..e].to_string(),
                ));
            }
        }
        out.sort_by_key(|h: &(String, usize, char, String)| h.1);
        out
    };
    for cc in cassettes::coiled_coils(seq, HEPTAD_WINDOW, heptad_threshold, MIN_COILED_COIL) {
        report.coiled_coils.push(CoiledCoilReport {
            start: cc.start,
            end: cc.end,
            score: cc.score,
            disorder: disorder::fraction_disordered(&dis, cc.start, cc.end),
            complexity: stats::windowed_complexity(&seq[cc.start - 1..cc.end], 40),
            sites: heptad_sites(cc.start, cc.end, cc.register),
            clusters: Vec::new(),
        });
    }

    // Cassettes
    let p = periodogram(seq, matrix, settings);
    let best = p.best(TOLERANCE, HARMONIC_RATIO, MIN_Z);
    for region in repeats::regions(&p, &best, threshold, 5, TOLERANCE) {
        let residues = &seq[region.start - 1..region.end];
        if let Some(tract) = low_complexity(region.start, residues, region.period) {
            report.tracts.push(tract);
            continue;
        }
        let dfrac = disorder::fraction_disordered(&dis, region.start, region.end);
        let (heptad, register) = cassettes::heptad_score(residues);
        let in_coiled_coil = report.coiled_coils.iter().any(|cc| {
            (region.end.min(cc.end) as f64 - region.start.max(cc.start) as f64 + 1.0)
                / residues.len() as f64
                >= 0.5
        });
        let complexity = stats::windowed_complexity(residues, 40);
        let kind = if in_coiled_coil
            || (heptad >= heptad_threshold && residues.len() >= MIN_COILED_COIL)
        {
            CassetteKind::CoiledCoil
        } else if dfrac >= DISORDERED || complexity < FOLDED_COMPLEXITY {
            CassetteKind::Disordered
        } else {
            CassetteKind::Structured
        };
        let mut c = CassetteReport {
            id: format!("{name}:C{}", report.cassettes.len() + 1),
            start: region.start,
            end: region.end,
            period: region.period,
            max_z: region.max_z,
            disorder: dfrac,
            complexity,
            heptad,
            kind,
            alignment: None,
            motifs: Vec::new(),
            heptad_sites: Vec::new(),
            cartoon: String::new(),
            label: String::new(),
            elm_bearing: false,
            analysed: false,
            composite: None,
            types: None,
        };
        if kind == CassetteKind::Structured && !o.include_ordered {
            report.cassettes.push(c);
            continue;
        }
        if kind == CassetteKind::CoiledCoil {
            c.heptad_sites = heptad_sites(region.start, region.end, register);
        }
        let aligned = cassettes::align(
            residues,
            region.start,
            region.period,
            matrix,
            &AlignSettings::default(),
        )
        .map(|alignment| {
            // Units in a regular pattern of subtypes (abab): grow the
            // cassette's unit to the pattern, since the variation between
            // units is what's of interest
            let types = cassettes::unit_types(&alignment, residues);
            if let Some(t) = types.as_ref().filter(|t| t.p <= SUBTYPE_P) {
                if let Some(m) = t.regular {
                    if let Some(grown) = cassettes::align(
                        residues,
                        region.start,
                        m * region.period,
                        matrix,
                        &AlignSettings::default(),
                    ) {
                        let composite = Composite {
                            sub_period: region.period,
                            parts: m,
                            pattern: t.pattern.clone(),
                            p: t.p,
                            grown: true,
                        };
                        let types = cassettes::unit_types(&grown, residues);
                        return (grown, Some(composite), types);
                    }
                }
            }
            // Or the periodogram's period may already be the composite
            let composite = cassettes::sub_units(
                residues,
                region.start,
                region.period,
                matrix,
                &AlignSettings::default(),
            )
            .filter(|s| s.alternation.p <= SUBTYPE_P)
            .map(|s| Composite {
                sub_period: s.sub_period,
                parts: s.alternation.k,
                pattern: s.alternation.pattern.clone(),
                p: s.alternation.p,
                grown: false,
            });
            (alignment, composite, types)
        });
        if let Some((alignment, composite, types)) = aligned {
            c.period = alignment.period;
            c.composite = composite;
            c.types = types;
            let mut motifs = Vec::new();
            // A cassette is of interest only if it has at least two
            // complete units and an ELM class in phase with the unit
            let mut elm_bearing = false;
            for (class, spans) in &site_spans {
                let Some(m) = cassettes::motif_in_cassette(class, spans, &alignment) else {
                    continue;
                };
                let cum = cumulative_for(class, model_caches);
                let first = alignment.units.first().unwrap().start;
                let last = alignment.units.last().unwrap().end;
                let expected = cum[last] - cum[first - 1];
                // Keep what's informative: motifs in phase with the unit,
                // and one-offs or scattered sites that chance doesn't explain
                let surprising =
                    melm::clusters::ln_poisson_upper_tail(m.sites.len(), expected) < (0.05f64).ln();
                let keep = match m.kind {
                    MotifKind::Periodic | MotifKind::Degenerate | MotifKind::Variant => true,
                    MotifKind::UnitSpecific => expected < 0.2 || surprising,
                    MotifKind::Scattered => surprising,
                };
                elm_bearing |= matches!(
                    m.kind,
                    MotifKind::Periodic | MotifKind::Degenerate | MotifKind::Variant
                );
                if keep {
                    motifs.push((m, expected));
                }
            }
            motifs.sort_by(|a, b| {
                let rank = |m: &MotifInCassette| match m.kind {
                    MotifKind::Periodic => 0,
                    MotifKind::Degenerate => 1,
                    MotifKind::Variant => 2,
                    MotifKind::Scattered => 3,
                    MotifKind::UnitSpecific => 4,
                };
                (rank(&a.0), a.0.phase_p.partial_cmp(&b.0.phase_p).unwrap())
                    .partial_cmp(&(rank(&b.0), std::cmp::Ordering::Equal))
                    .unwrap()
                    .then(a.0.class.cmp(&b.0.class))
            });
            let shown: Vec<MotifInCassette> = motifs.iter().map(|m| m.0.clone()).collect();
            c.cartoon = cassettes::cartoon(&alignment, seq, &shown, 40);
            c.motifs = motifs;
            c.alignment = Some(alignment);
            c.elm_bearing = elm_bearing && c.alignment.as_ref().unwrap().full_units() >= 2;
        }
        // Repeats without an in-phase ELM class are still reported, as
        // plain repeats: no motif table, families or subtypes
        c.analysed = c.elm_bearing || (o.all_repeats && c.alignment.is_some());
        if !c.analysed && c.kind != CassetteKind::Structured {
            c.composite = None;
            c.types = None;
            c.cartoon.clear();
            c.label = format!(
                "r{}",
                report.cassettes.iter().filter(|x| x.plain()).count() + 1
            );
        }
        report.cassettes.push(c);
    }

    // Clusters, calibrated on block shuffles of this protein
    let mut observed: Vec<(String, Cluster, Vec<Site>)> = Vec::new();
    for (class, spans) in &site_spans {
        if spans.len() < MIN_CLUSTER_SITES {
            continue;
        }
        let class_sites: Vec<Site> = spans
            .iter()
            .map(|&(start, end)| Site { start, end })
            .collect();
        let cum = cumulative_for(class, model_caches);
        if let Some(cl) = best_cluster(&class_sites, &cum, MIN_CLUSTER_SITES, MAX_SPAN) {
            if cl.score >= CLUSTER_SCORE {
                observed.push((class.clone(), cl, class_sites));
            }
        }
    }
    let mut beaten: HashMap<&str, u32> = HashMap::new();
    let mut rng = Rng::new(record.sequence.len() as u64 * 7919 + 1);
    for _ in 0..o.shuffles {
        let shuffled = block_shuffle(seq, BLOCK, &mut rng);
        let text = String::from_utf8_lossy(&shuffled);
        let mut sb: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
        for a in assigner.assign(caches, &text, &Regions::default()) {
            sb.entry(a.elm).or_default().push((a.start, a.end));
        }
        for (class, cl, _) in &observed {
            let Some(m) = sb.get(class) else { continue };
            let s = sites(m);
            if s.len() < MIN_CLUSTER_SITES {
                continue;
            }
            let cum = cumulative_for(class, model_caches);
            if best_cluster(&s, &cum, MIN_CLUSTER_SITES, MAX_SPAN)
                .is_some_and(|b| b.score >= cl.score)
            {
                *beaten.entry(class.as_str()).or_default() += 1;
            }
        }
    }
    for (class, cl, class_sites) in &observed {
        let p_block =
            (1.0 + *beaten.get(class.as_str()).unwrap_or(&0) as f64) / (1.0 + o.shuffles as f64);
        if p_block > CLUSTER_P {
            continue;
        }
        let dfrac = disorder::fraction_disordered(&dis, cl.start, cl.end);
        let in_coiled_coil = report
            .coiled_coils
            .iter()
            .any(|cc| cl.start <= cc.end && cc.start <= cl.end);
        if dfrac < DISORDERED
            && !in_coiled_coil
            && stats::windowed_complexity(&seq[cl.start - 1..cl.end], 40) >= FOLDED_COMPLEXITY
            && !o.include_ordered
        {
            continue;
        }
        // Relation to cassettes: the one it overlaps most
        let mut relation = "landing strip, no sequence repeat".to_string();
        let mut cassette = None;
        let mut spacing_periods = None;
        let span = (cl.end - cl.start + 1) as f64;
        let contained: Vec<String> = report
            .cassettes
            .iter()
            .filter(|c| {
                (c.kind != CassetteKind::Structured || o.include_ordered)
                    && c.start >= cl.start
                    && c.end <= cl.end
            })
            .map(|c| {
                if c.plain() {
                    format!("plain repeat {}", c.label)
                } else {
                    format!("cassette {}", c.id)
                }
            })
            .collect();
        if !contained.is_empty() {
            relation = format!("landing strip containing {}", contained.join(", "));
        }
        if let Some((c, overlap)) = report
            .cassettes
            .iter()
            .filter(|c| c.kind != CassetteKind::Structured || o.include_ordered)
            .map(|c| {
                (
                    c,
                    (cl.end.min(c.end) as f64 - cl.start.max(c.start) as f64 + 1.0).max(0.0) / span,
                )
            })
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
        {
            if overlap >= 0.2 {
                cassette = Some(c.id.clone());
                spacing_periods = Some(cl.mean_spacing / c.period as f64);
                let in_phase = c
                    .motifs
                    .iter()
                    .find(|m| &m.0.class == class)
                    .map(|m| m.0.kind);
                relation = match in_phase {
                    Some(MotifKind::Periodic) if overlap >= 0.5 => {
                        format!("in cassette, in phase ({:.0}% inside)", overlap * 100.0)
                    }
                    Some(MotifKind::Degenerate) if overlap >= 0.5 => format!(
                        "in cassette, in phase in some units ({:.0}% inside)",
                        overlap * 100.0
                    ),
                    Some(MotifKind::Variant) if overlap >= 0.5 => format!(
                        "in cassette, in phase in a unit variant ({:.0}% inside)",
                        overlap * 100.0
                    ),
                    _ if !contained.is_empty() => relation.clone(),
                    _ => format!(
                        "partly in {}, not in phase ({:.0}% inside)",
                        if c.plain() {
                            "plain repeat"
                        } else {
                            "cassette"
                        },
                        overlap * 100.0
                    ),
                };
            }
        }
        report.clusters.push(ClusterReport {
            class: class.clone(),
            cluster: cl.clone(),
            sites: class_sites[cl.first..=cl.last].to_vec(),
            p_block,
            disorder: dfrac,
            relation,
            cassette,
            spacing_periods,
        });
    }
    report
        .clusters
        .sort_by(|a, b| b.cluster.score.partial_cmp(&a.cluster.score).unwrap());
    for cc in report.coiled_coils.iter_mut() {
        cc.clusters = report
            .clusters
            .iter()
            .filter(|cl| cl.cluster.start <= cc.end && cc.start <= cl.cluster.end)
            .map(|cl| format!("{} {}-{}", cl.class, cl.cluster.start, cl.cluster.end))
            .collect();
    }

    // Co-clustering: overlapping clusters of different classes, split by
    // whether their sites share residues (overlapping patterns) or not
    for i in 0..report.clusters.len() {
        for j in i + 1..report.clusters.len() {
            let (a, b) = (&report.clusters[i], &report.clusters[j]);
            if a.cluster.end < b.cluster.start || b.cluster.end < a.cluster.start {
                continue;
            }
            let residues = |s: &[Site]| {
                s.iter()
                    .flat_map(|x| x.start..=x.end)
                    .collect::<std::collections::HashSet<usize>>()
            };
            let (ra, rb) = (residues(&a.sites), residues(&b.sites));
            let shared = ra.intersection(&rb).count() as f64 / ra.len().min(rb.len()).max(1) as f64;
            let shared_sites = a
                .sites
                .iter()
                .filter(|s| b.sites.iter().any(|t| s.start <= t.end && t.start <= s.end))
                .count();
            report.coclusters.push((
                a.class.clone(),
                b.class.clone(),
                a.sites.len(),
                shared_sites,
                shared,
                if shared >= 0.5 {
                    "same sites (overlapping patterns)"
                } else if shared_sites > 0 {
                    "partly the same sites, partly interleaved"
                } else {
                    "interleaved, distinct sites"
                },
            ));
        }
    }
    assign_families(&mut report, matrix);
    report.disorder_track = dis;
    let _ = library;
    report
}

/// Group a protein's aligned cassettes into families by unit profile
/// similarity and label them A1, B1, A2, ... in sequence order
fn assign_families(report: &mut ProteinReport, matrix: &Matrix) {
    let aligned: Vec<usize> = (0..report.cassettes.len())
        .filter(|&i| report.cassettes[i].alignment.is_some() && report.cassettes[i].analysed)
        .collect();
    let mut family: Vec<usize> = (0..report.cassettes.len()).collect();
    fn root(f: &mut [usize], mut i: usize) -> usize {
        while f[i] != i {
            f[i] = f[f[i]];
            i = f[i];
        }
        i
    }
    for (x, &i) in aligned.iter().enumerate() {
        for &j in &aligned[x + 1..] {
            let (a, b) = (&report.cassettes[i], &report.cassettes[j]);
            let ratio = a.period.max(b.period) as f64 / a.period.min(b.period).max(1) as f64;
            if ratio > 1.25 {
                continue;
            }
            let sim = cassettes::profile_similarity(
                &a.alignment.as_ref().unwrap().profile,
                &b.alignment.as_ref().unwrap().profile,
                matrix,
            );
            report.similarities.push((i, j, sim));
            if sim >= FAMILY_SIMILARITY {
                let (ri, rj) = (root(&mut family, i), root(&mut family, j));
                family[ri.max(rj)] = ri.min(rj);
            }
        }
    }
    // Subtypes of mixed cassettes compared with the other cassettes
    for &i in &aligned {
        let Some(t) = report.cassettes[i].mixed() else {
            continue;
        };
        for (k, profile) in t.profiles.iter().enumerate() {
            for &j in aligned.iter().filter(|&&j| j != i) {
                // Only other families: within its own family a subtype is
                // like the other cassettes by construction
                if root(&mut family, i) == root(&mut family, j) {
                    continue;
                }
                let b = &report.cassettes[j];
                let ratio =
                    profile.len().max(b.period) as f64 / profile.len().min(b.period).max(1) as f64;
                if ratio > 1.25 {
                    continue;
                }
                let sim = cassettes::profile_similarity(
                    profile,
                    &b.alignment.as_ref().unwrap().profile,
                    matrix,
                );
                if sim >= FAMILY_SIMILARITY {
                    report.subtype_matches.push((i, k, j, sim));
                }
            }
        }
    }
    let mut letters: HashMap<usize, (char, usize)> = HashMap::new();
    for &i in &aligned {
        let r = root(&mut family, i);
        let next = (b'A' + letters.len().min(25) as u8) as char;
        let e = letters.entry(r).or_insert((next, 0));
        e.1 += 1;
        report.cassettes[i].label = format!("{}{}", e.0, e.1);
    }
}

fn family_of(label: &str) -> char {
    label.chars().next().unwrap_or('?')
}

/// End-to-end schematic of a protein: disorder, cassettes by family, coiled
/// coils and the strongest motif clusters on one scale, then the order of
/// cassettes and linkers as a line
fn architecture(r: &ProteinReport) -> String {
    let mut out = String::new();
    let len = r.length;
    let width = SCHEMATIC_WIDTH.min(len).max(1);
    let scale = len as f64 / width as f64;
    // Residues covered by schematic column c
    let cell = |c: usize| {
        let from = (c as f64 * scale).floor() as usize + 1;
        let to = (((c + 1) as f64 * scale).floor() as usize).clamp(from, len);
        (from, to)
    };
    let track = |mark: &dyn Fn(usize, usize) -> Option<char>| -> String {
        (0..width)
            .map(|c| {
                let (from, to) = cell(c);
                mark(from, to).unwrap_or('.')
            })
            .collect()
    };
    let _ = writeln!(out, "\nArchitecture (1 column = {scale:.1} aa):");
    // Ruler: a tick every 10 columns, labelled with its residue
    let mut ruler = vec![b' '; width + 8];
    for c in (0..width).step_by(10) {
        let label = cell(c).0.to_string();
        ruler[c] = b'|';
        for (k, ch) in label.bytes().enumerate() {
            if c + 1 + k < ruler.len() {
                ruler[c + 1 + k] = ch;
            }
        }
    }
    let _ = writeln!(
        out,
        "  {:<10}{}",
        "residue",
        String::from_utf8_lossy(&ruler).trim_end()
    );
    let _ = writeln!(
        out,
        "  {:<10}{}",
        "disorder",
        track(&|from, to| {
            let d = r.disorder_track[from - 1..to].iter().sum::<f64>() / (to - from + 1) as f64;
            Some(if d >= DISORDERED { '~' } else { '=' })
        })
    );
    let _ = writeln!(
        out,
        "  {:<10}{}",
        "cassettes",
        track(&|from, to| {
            r.cassettes
                .iter()
                .find(|c| c.start <= to && from <= c.end)
                .map(|c| {
                    if c.label.is_empty() {
                        '#'
                    } else if c.plain() {
                        'r'
                    } else {
                        family_of(&c.label)
                    }
                })
        })
    );
    if !r.tracts.is_empty() {
        let _ = writeln!(
            out,
            "  {:<10}{}",
            "low cplx",
            track(&|from, to| {
                r.tracts
                    .iter()
                    .find(|t| t.start <= to && from <= t.end)
                    .map(|t| t.residues.chars().next().unwrap().to_ascii_lowercase())
            })
        );
    }
    // Unit subtypes along mixed and composite cassettes: residue ranges
    // with their subtype letter
    let mut typed: Vec<(usize, usize, char)> = Vec::new();
    for c in &r.cassettes {
        let Some(a) = &c.alignment else { continue };
        if let Some(t) = c.mixed() {
            for (u, l) in a.units.iter().zip(t.pattern.chars()) {
                typed.push((u.start, u.end, l));
            }
        } else if let Some(k) = &c.composite {
            // Sub-units approximated by equal parts of each unit
            let mut letters = k.pattern.chars();
            for u in &a.units {
                let len = u.end - u.start + 1;
                for part in 0..k.parts {
                    let Some(l) = letters.next() else { break };
                    let from = u.start + part * len / k.parts;
                    let to = u.start + (part + 1) * len / k.parts - 1;
                    typed.push((from, to.max(from), l));
                }
            }
        }
    }
    if !typed.is_empty() {
        let _ = writeln!(
            out,
            "  {:<10}{}",
            "subtypes",
            track(&|from, to| {
                // The subtype covering most of the cell
                typed
                    .iter()
                    .filter(|t| t.0 <= to && from <= t.1)
                    .max_by_key(|t| t.1.min(to) + 1 - t.0.max(from))
                    .map(|t| t.2)
            })
        );
    }
    if !r.coiled_coils.is_empty() {
        let _ = writeln!(
            out,
            "  {:<10}{}",
            "coils",
            track(&|from, to| {
                r.coiled_coils
                    .iter()
                    .any(|cc| cc.start <= to && from <= cc.end)
                    .then_some('h')
            })
        );
    }
    // Strongest cluster per class, the top few
    let mut seen = std::collections::HashSet::new();
    for cl in r
        .clusters
        .iter()
        .filter(|cl| seen.insert(cl.class.clone()))
        .take(6)
    {
        let name: String = cl.class.chars().take(9).collect();
        let _ = writeln!(
            out,
            "  {:<10}{}",
            name,
            track(&|from, to| {
                if cl.sites.iter().any(|s| s.start <= to && from <= s.end) {
                    Some('*')
                } else if cl.cluster.start <= to && from <= cl.cluster.end {
                    Some('-')
                } else {
                    None
                }
            })
        );
    }
    let legend = "  disorder ~ disordered, = ordered; ELM cassettes by family letter, r plain repeat (no ELM in phase), # structured repeat; low-complexity tracts by main residue; unit subtypes a/b/c; coils h; clusters * site, - cluster span";
    let _ = writeln!(out, "{legend}");

    // Linear order: N-term, cassettes and linkers, C-term
    let mut line = String::from("N");
    let mut at = 1;
    for c in &r.cassettes {
        if c.start > at {
            let _ = write!(line, " -{}- ", c.start - at);
        } else {
            line.push(' ');
        }
        let units = c.alignment.as_ref().map_or_else(
            || format!("~{}", (c.end - c.start + 1) / c.period.max(1)),
            |a| a.units.len().to_string(),
        );
        let name = if c.label.is_empty() { "#" } else { &c.label };
        let sub = c.composite.as_ref().map_or(String::new(), |k| {
            format!(" = {}x{} {}", k.parts, k.sub_period, &"abc"[..k.parts])
        }) + &c.mixed().map_or(String::new(), |t| {
            format!(
                " {} {}",
                if arrangement(&t.pattern) == "in blocks" {
                    "blocks"
                } else {
                    "mixed"
                },
                short(&t.pattern)
            )
        });
        let _ = write!(
            line,
            "[{name} {}-{} p{}x{units}{sub}]",
            c.start, c.end, c.period
        );
        at = c.end + 1;
    }
    if len >= at {
        let _ = write!(line, " -{}- ", len - at + 1);
    } else {
        line.push(' ');
    }
    line.push('C');
    let _ = writeln!(out, "  {line}");

    // Families: members, similarity, and how they're arranged
    let labelled: Vec<&CassetteReport> = r
        .cassettes
        .iter()
        .filter(|c| c.analysed && !c.label.is_empty())
        .collect();
    let mut order: Vec<char> = Vec::new();
    for c in &labelled {
        let f = family_of(&c.label);
        if !order.contains(&f) {
            order.push(f);
        }
    }
    for f in &order {
        let members: Vec<usize> = (0..r.cassettes.len())
            .filter(|&i| !r.cassettes[i].label.is_empty() && family_of(&r.cassettes[i].label) == *f)
            .collect();
        let sims: Vec<f64> = r
            .similarities
            .iter()
            .filter(|s| members.contains(&s.0) && members.contains(&s.1))
            .map(|s| s.2)
            .collect();
        let periods: Vec<String> = members
            .iter()
            .map(|&i| r.cassettes[i].period.to_string())
            .collect();
        let ids: Vec<String> = members
            .iter()
            .map(|&i| {
                let c = &r.cassettes[i];
                format!("{} ({}-{})", c.label, c.start, c.end)
            })
            .collect();
        let _ = writeln!(
            out,
            "  Family {f}: {}; period {}{}",
            ids.join(", "),
            periods.join("/"),
            if sims.is_empty() {
                String::new()
            } else {
                format!(
                    "; unit similarity {:.2}-{:.2}",
                    sims.iter().cloned().fold(f64::INFINITY, f64::min),
                    sims.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
                )
            }
        );
    }
    let sequence: Vec<char> = labelled.iter().map(|c| family_of(&c.label)).collect();
    if sequence.len() >= 2 {
        let text: String = sequence
            .iter()
            .map(|c| c.to_string())
            .collect::<Vec<_>>()
            .join(" ");
        // Interleaved: a family recurs after another family's cassette
        let interleaved = (0..sequence.len()).any(|i| {
            (i + 1..sequence.len()).any(|j| {
                sequence[j] == sequence[i] && sequence[i + 1..j].iter().any(|&x| x != sequence[i])
            })
        });
        let kind = if order.len() == 1 {
            "one family, repeated in separate blocks"
        } else if interleaved {
            "interleaved families"
        } else {
            "distinct families in sequence"
        };
        let _ = writeln!(out, "  Order: {text} ({kind})");
    }
    for c in &labelled {
        if let Some(k) = &c.composite {
            let _ =
                writeln!(
                out,
                "  {}'s unit of {} is {} sub-units of {} with subtypes in a regular order ({}{})",
                c.label,
                c.period,
                k.parts,
                k.sub_period,
                short(&k.pattern),
                if k.grown { ", grown from the sub-unit" } else { "" }
            );
        }
        if let Some(t) = c.mixed() {
            let _ = writeln!(
                out,
                "  {} mixes {} unit subtypes {}: {} (silhouette {:.2}, p {:.3})",
                c.label,
                t.types,
                arrangement(&t.pattern),
                short(&t.pattern),
                t.silhouette,
                t.p
            );
        }
    }
    for m in &r.subtype_matches {
        let _ = writeln!(
            out,
            "  {} subtype {} resembles {} (unit similarity {:.2})",
            r.cassettes[m.0].label,
            (b'a' + m.1 as u8) as char,
            r.cassettes[m.2].label,
            m.3
        );
    }
    out
}

fn render(r: &ProteinReport) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "\n=== {} ({}, {} aa, {:.0}% predicted disordered)",
        r.name,
        r.accession,
        r.length,
        r.disorder * 100.0
    );
    let active: Vec<&CassetteReport> = r
        .cassettes
        .iter()
        .filter(|c| c.alignment.is_some() && c.analysed)
        .collect();
    let skipped: Vec<&CassetteReport> = r
        .cassettes
        .iter()
        .filter(|c| c.kind == CassetteKind::Structured && !c.analysed)
        .collect();
    let plain: Vec<&CassetteReport> = r.cassettes.iter().filter(|c| c.plain()).collect();
    if r.cassettes.is_empty() {
        let _ = writeln!(out, "No repeats.");
    }
    for c in &skipped {
        let _ = writeln!(
            out,
            "{} {}-{} period {} ({}, {:.0}% predicted disordered, complexity {:.2})",
            c.id,
            c.start,
            c.end,
            c.period,
            c.kind.label(),
            c.disorder * 100.0,
            c.complexity
        );
    }
    for c in &plain {
        let (units, consensus) = c.alignment.as_ref().map_or_else(
            || {
                (
                    format!("~{}", (c.end - c.start + 1) / c.period.max(1)),
                    String::new(),
                )
            },
            |a| {
                (
                    a.units.len().to_string(),
                    format!(
                        ", consensus {}",
                        a.columns
                            .iter()
                            .map(|col| col.consensus as char)
                            .collect::<String>()
                    ),
                )
            },
        );
        let _ = writeln!(
            out,
            "Plain repeat {} {}-{}: period {}, {} units{}, {:.0}% predicted disordered; no ELM class in phase with the unit",
            c.label, c.start, c.end, c.period, units, consensus, c.disorder * 100.0
        );
    }
    if !r.tracts.is_empty() {
        let list: Vec<String> = r
            .tracts
            .iter()
            .map(|t| format!("{} {}-{}", t.name(), t.start, t.end))
            .collect();
        let _ = writeln!(
            out,
            "Low-complexity tracts (not analysed as cassettes): {}",
            list.join(", ")
        );
    }
    if !r.cassettes.is_empty() || !r.coiled_coils.is_empty() || !r.tracts.is_empty() {
        out += &architecture(r);
    }
    for c in &active {
        let a = c.alignment.as_ref().unwrap();
        let _ = writeln!(
            out,
            "\n--- Cassette {} [{}] {}-{}: {}, period {} (z {:.1}), {} units, {:.0}% predicted disordered, complexity {:.2}, heptad score {:.2}",
            c.id, c.label, c.start, c.end, c.kind.label(), c.period, c.max_z, a.units.len(), c.disorder * 100.0, c.complexity, c.heptad
        );
        if let Some(k) = &c.composite {
            let _ = writeln!(
                out,
                "Composite unit: {} sub-units of period {}, subtypes {} (p {:.3}){}",
                k.parts,
                k.sub_period,
                short(&k.pattern),
                k.p,
                if k.grown {
                    "; cassette grown from the sub-unit"
                } else {
                    ""
                }
            );
        }
        if let Some(t) = &c.types {
            let _ = writeln!(
                out,
                "Unit subtypes: {} types, {} (silhouette {:.2}, p {:.3}){}",
                t.types,
                short(&t.pattern),
                t.silhouette,
                t.p,
                if t.p > SUBTYPE_P {
                    ": not significant"
                } else if t.regular.is_some() {
                    ": regular"
                } else if arrangement(&t.pattern) == "in blocks" {
                    ": irregular, in blocks"
                } else {
                    ": irregular, interleaved"
                }
            );
        }
        let periodic: Vec<&str> = c
            .motifs
            .iter()
            .filter(|m| m.0.kind == MotifKind::Periodic)
            .map(|m| m.0.class.as_str())
            .collect();
        let category = if periodic.is_empty() {
            "ELM sites beyond chance, not in phase with the unit"
        } else {
            "motifs in the repeat unit"
        };
        let _ = writeln!(out, "Category: {category}");
        out += &c.cartoon;
        if !c.motifs.is_empty() {
            let _ = writeln!(
                out,
                "{:<26} {:<13} {:>5} {:>6} {:>7} {:>9} {:>9} {:>4} {:>6} {:>9} {:>6} {:>6}",
                "class",
                "kind",
                "sites",
                "units",
                "expect",
                "phase R",
                "phase p",
                "/u",
                "col",
                "modulo p",
                "space",
                "cons"
            );
            for (m, expected) in &c.motifs {
                let _ = writeln!(
                    out,
                    "{:<26} {:<13} {:>5} {:>3}/{:<2} {:>7.2} {:>9.2} {:>9.1e} {:>4} {:>6} {:>9.1e} {:>5.1}p {:>5.2}x",
                    m.class,
                    m.kind.label(),
                    m.sites.len(),
                    m.units_with,
                    a.units.len(),
                    expected,
                    m.phase_r,
                    m.phase_p,
                    m.per_unit,
                    m.column,
                    m.modulo_p,
                    m.spacing_periods,
                    m.relative_conservation
                );
                if !m.missing_units.is_empty() && m.kind == MotifKind::Periodic {
                    let missing: Vec<String> = m
                        .missing_units
                        .iter()
                        .map(|u| format!("{}-{}", a.units[*u].start, a.units[*u].end))
                        .collect();
                    let _ = writeln!(out, "{:>28}missing from units {}", "", missing.join(", "));
                }
                if m.kind == MotifKind::UnitSpecific {
                    let at: Vec<String> = m.sites.iter().map(|s| s.to_string()).collect();
                    let _ = writeln!(out, "{:>28}one-off at {}", "", at.join(", "));
                }
            }
        }
        if !c.heptad_sites.is_empty() {
            let _ = writeln!(out, "Modification sites by heptad position (a/d = core, e/g = flanking salt bridges, b/c/f = surface):");
            for (class, pos, letter, site) in &c.heptad_sites {
                let _ = writeln!(out, "  {letter}  {pos:>5}  {class:<24} {site}");
            }
        }
    }
    for cc in &r.coiled_coils {
        let _ =
            writeln!(
            out,
            "\n--- {} {}-{} (heptad score {:.2}, {:.0}% predicted disordered, complexity {:.2})",
            if cc.disorder < DISORDERED && cc.complexity >= FOLDED_COMPLEXITY {
                "Heptad segment in ordered sequence (possibly a helix of a folded domain)"
            } else {
                "Coiled-coil-like segment"
            },
            cc.start, cc.end, cc.score, cc.disorder * 100.0, cc.complexity
        );
        if cc.sites.is_empty() {
            let _ = writeln!(out, "No modification sites.");
        } else {
            let _ = writeln!(out, "Modification sites by heptad position (a/d = core, e/g = flanking salt bridges, b/c/f = surface):");
            for (class, pos, letter, site) in &cc.sites {
                let _ = writeln!(out, "  {letter}  {pos:>5}  {class:<24} {site}");
            }
        }
        if !cc.clusters.is_empty() {
            let _ = writeln!(
                out,
                "Overlapping motif clusters: {}",
                cc.clusters.join("; ")
            );
        }
    }
    if !r.clusters.is_empty() {
        let _ = writeln!(
            out,
            "\n--- Motif clusters (block-shuffle p ≤ {CLUSTER_P}, mostly disordered)"
        );
        for cl in &r.clusters {
            let c = &cl.cluster;
            let _ = writeln!(
                out,
                "{:<26} {:>5}-{:<5} {:>2} sites (expected {:.2}) score {:>5.1} p {:.2}  spacing {:.1}±{:.1}{}  {}",
                cl.class,
                c.start,
                c.end,
                c.sites,
                c.expected,
                c.score,
                cl.p_block,
                c.mean_spacing,
                c.spacing_sd,
                cl.spacing_periods.map_or(String::new(), |s| format!(" ({s:.2} periods)")),
                cl.relation
            );
        }
    }
    if !r.coclusters.is_empty() {
        let _ = writeln!(out, "\n--- Co-clustering classes");
        for (a, b, n, shared, frac, kind) in &r.coclusters {
            let _ = writeln!(
                out,
                "{a} + {b}: {shared} of {n} sites overlap, {:.0}% of residues shared: {kind}",
                frac * 100.0
            );
        }
    }
    out
}

fn write_tsv<'a>(
    dir: &str,
    reports: impl Iterator<Item = &'a ProteinReport>,
) -> std::io::Result<()> {
    use std::io::Write;
    std::fs::create_dir_all(dir)?;
    let mut cassettes = std::fs::File::create(format!("{dir}/cassettes.tsv"))?;
    let mut motifs = std::fs::File::create(format!("{dir}/cassette_motifs.tsv"))?;
    let mut clusters = std::fs::File::create(format!("{dir}/clusters.tsv"))?;
    let mut coclusters = std::fs::File::create(format!("{dir}/coclusters.tsv"))?;
    let mut coiled = std::fs::File::create(format!("{dir}/coiled_coils.tsv"))?;
    writeln!(
        coiled,
        "protein\tstart\tend\theptad_score\tdisorder\tcomplexity\tmod_sites\toverlapping_clusters"
    )?;
    writeln!(cassettes, "cassette\tprotein\tstart\tend\tperiod\tmax_z\tunits\tdisorder\tcomplexity\theptad\tkind\tclass\tperiodic_motifs")?;
    writeln!(motifs, "cassette\tclass\tkind\tsites\tunits_with\tunits\texpected\tphase_r\tphase_p\tper_unit\tcolumn\tmodulo_r\tmodulo_p\tmean_spacing\tspacing_periods\trelative_conservation\tsite_starts")?;
    writeln!(clusters, "protein\tclass\tstart\tend\tsites\texpected\tscore\tp_block\tdisorder\tmean_spacing\tspacing_sd\tspacing_cv\tcassette\tspacing_periods\trelation\tsite_starts")?;
    writeln!(
        coclusters,
        "protein\tclass_a\tclass_b\tsites_a\tsites_overlapping\tshared_residue_fraction\tkind"
    )?;
    for r in reports {
        for c in &r.cassettes {
            let units = c.alignment.as_ref().map_or(0, |a| a.units.len());
            let periodic: Vec<&str> = c
                .motifs
                .iter()
                .filter(|m| m.0.kind == MotifKind::Periodic)
                .map(|m| m.0.class.as_str())
                .collect();
            writeln!(
                cassettes,
                "{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{:.3}\t{:.3}\t{:.3}\t{}\t{}\t{}",
                c.id,
                r.accession,
                c.start,
                c.end,
                c.period,
                c.max_z,
                units,
                c.disorder,
                c.complexity,
                c.heptad,
                c.kind.label(),
                c.class(),
                periodic.join(",")
            )?;
            for (m, e) in &c.motifs {
                let starts: Vec<String> = m.sites.iter().map(|s| s.to_string()).collect();
                writeln!(
                    motifs,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3}\t{:.3e}\t{}\t{}\t{:.3}\t{:.3e}\t{:.2}\t{:.3}\t{:.3}\t{}",
                    c.id, m.class, m.kind.label(), m.sites.len(), m.units_with, units, e, m.phase_r, m.phase_p, m.per_unit, m.column, m.modulo_r, m.modulo_p, m.mean_spacing, m.spacing_periods, m.relative_conservation, starts.join(",")
                )?;
            }
        }
        for cl in &r.clusters {
            let c = &cl.cluster;
            let starts: Vec<String> = cl.sites.iter().map(|s| s.start.to_string()).collect();
            writeln!(
                clusters,
                "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.2}\t{:.3}\t{:.3}\t{:.2}\t{:.2}\t{:.3}\t{}\t{}\t{}\t{}",
                r.accession, cl.class, c.start, c.end, c.sites, c.expected, c.score, cl.p_block, cl.disorder, c.mean_spacing, c.spacing_sd, c.spacing_cv(),
                cl.cassette.as_deref().unwrap_or(""), cl.spacing_periods.map_or(String::new(), |s| format!("{s:.3}")), cl.relation, starts.join(",")
            )?;
        }
        for cc in &r.coiled_coils {
            let sites: Vec<String> = cc
                .sites
                .iter()
                .map(|(c, p, l, s)| format!("{c}:{p}:{l}:{s}"))
                .collect();
            writeln!(
                coiled,
                "{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{}\t{}",
                r.accession,
                cc.start,
                cc.end,
                cc.score,
                cc.disorder,
                cc.complexity,
                sites.join(","),
                cc.clusters.join(";")
            )?;
        }
        for (a, b, n, shared, frac, kind) in &r.coclusters {
            writeln!(
                coclusters,
                "{}\t{a}\t{b}\t{n}\t{shared}\t{frac:.3}\t{kind}",
                r.accession
            )?;
        }
    }
    Ok(())
}

/// The whole-protein schematic as JSON, for plotting
fn architecture_json(r: &ProteinReport) -> serde_json::Value {
    let cassettes: Vec<serde_json::Value> = r
        .cassettes
        .iter()
        .map(|c| {
            let composite = c.composite.as_ref().map(|k| {
                serde_json::json!({"sub_period": k.sub_period, "parts": k.parts, "pattern": k.pattern, "p": k.p, "grown": k.grown})
            });
            let mixed = c
                .mixed()
                .map(|t| serde_json::json!({"types": t.types, "pattern": t.pattern, "p": t.p, "arrangement": arrangement(&t.pattern)}));
            serde_json::json!({
                "id": c.id, "label": c.label, "class": c.class(),
                "family": if c.label.is_empty() || c.plain() { None } else { Some(family_of(&c.label).to_string()) },
                "start": c.start, "end": c.end, "period": c.period, "z": c.max_z, "kind": c.kind.label(),
                "units": c.alignment.as_ref().map(|a| a.units.iter().map(|u| [u.start, u.end]).collect::<Vec<_>>()),
                "periodic_motifs": c.motifs.iter().filter(|m| m.0.kind == MotifKind::Periodic).map(|m| m.0.class.clone()).collect::<Vec<_>>(),
                "composite": composite, "mixed": mixed,
            })
        })
        .collect();
    let similarities: Vec<serde_json::Value> = r
        .similarities
        .iter()
        .map(|&(i, j, s)| serde_json::json!({"a": r.cassettes[i].id, "b": r.cassettes[j].id, "similarity": s}))
        .collect();
    let coils: Vec<serde_json::Value> = r
        .coiled_coils
        .iter()
        .map(|cc| serde_json::json!({"start": cc.start, "end": cc.end, "score": cc.score}))
        .collect();
    let mut seen = std::collections::HashSet::new();
    let clusters: Vec<serde_json::Value> = r
        .clusters
        .iter()
        .filter(|cl| seen.insert(cl.class.clone()))
        .take(8)
        .map(|cl| {
            serde_json::json!({
                "class": cl.class, "start": cl.cluster.start, "end": cl.cluster.end, "score": cl.cluster.score,
                "sites": cl.sites.iter().map(|s| [s.start, s.end]).collect::<Vec<_>>(),
                "relation": cl.relation, "cassette": cl.cassette,
            })
        })
        .collect();
    serde_json::json!({
        "protein": r.accession, "name": r.name, "length": r.length, "disorder": r.disorder_track,
        "cassettes": cassettes, "similarities": similarities,
        "tracts": r.tracts.iter().map(|t| serde_json::json!({"start": t.start, "end": t.end, "residues": t.residues, "name": t.name()})).collect::<Vec<_>>(), "coiled_coils": coils, "clusters": clusters,
    })
}

/// Per cassette JSON (aligned units and motif placements), for plotting
fn write_json<'a>(
    dir: &str,
    records: &[fasta::Record],
    reports: impl Iterator<Item = &'a ProteinReport>,
) -> std::io::Result<()> {
    std::fs::create_dir_all(dir)?;
    for r in reports {
        let record = records
            .iter()
            .find(|x| x.id.contains(&r.accession))
            .unwrap();
        let seq = record.sequence.as_bytes();
        if !r.cassettes.is_empty() || !r.coiled_coils.is_empty() || !r.tracts.is_empty() {
            std::fs::write(
                format!("{dir}/{}_architecture.json", r.name),
                serde_json::to_string_pretty(&architecture_json(r)).unwrap(),
            )?;
        }
        for c in r
            .cassettes
            .iter()
            .filter(|c| c.alignment.is_some() && c.analysed)
        {
            let a = c.alignment.as_ref().unwrap();
            let units: Vec<serde_json::Value> = a
                .units
                .iter()
                .map(|u| {
                    let residues: Vec<serde_json::Value> = (u.start..=u.end)
                        .map(|pos| {
                            let pl = a.place(pos).unwrap();
                            serde_json::json!({"pos": pos, "aa": (seq[pos - 1] as char).to_string(), "column": pl.column, "inserted": pl.inserted})
                        })
                        .collect();
                    serde_json::json!({"start": u.start, "end": u.end, "residues": residues})
                })
                .collect();
            let columns: Vec<serde_json::Value> = a
                .columns
                .iter()
                .map(|col| serde_json::json!({"consensus": (col.consensus as char).to_string(), "information": col.information, "occupancy": col.occupancy, "insertions": col.insertions}))
                .collect();
            let motifs: Vec<serde_json::Value> = c
                .motifs
                .iter()
                .map(|(m, e)| serde_json::json!({"class": m.class, "kind": m.kind.label(), "spans": m.spans, "units_with": m.units_with, "phase_p": m.phase_p, "expected": e}))
                .collect();
            let doc = serde_json::json!({
                "cassette": c.id, "protein": r.accession, "name": r.name, "start": c.start, "end": c.end,
                "period": c.period, "kind": c.kind.label(), "disorder": c.disorder, "heptad": c.heptad,
                "columns": columns, "units": units, "motifs": motifs,
            });
            std::fs::write(
                format!("{dir}/{}.json", c.id.replace(':', "_")),
                serde_json::to_string_pretty(&doc).unwrap(),
            )?;
        }
    }
    Ok(())
}
