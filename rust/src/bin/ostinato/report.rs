//! The ostinato report: repeats, cassettes, motif arrays and architecture,
//! per protein and per cassette.
//!
//!   ostinato PROTEINS.fasta [--library LIB.json] [--disorder SCORES.tsv]
//!            [--shuffles N] [--threshold Z] [--tsv DIR] [--json DIR]
//!            [--include-ordered] [--all-repeats]
//!
//! Methods and results are described in OSTINATO.md.
//!
//! For each protein:
//! 1. Disorder per residue: FoldIndex, or imported scores (--disorder, a TSV
//!    of protein, 1-based position, score 0-1; at least 0.5 = disordered).
//! 2. Repeats: the composition-corrected periodogram (EDSSMat62, threshold
//!    from block shuffles or --threshold) proposes seeds; each is grown by
//!    gapped wraparound alignment and kept if its gapped score beats
//!    shuffles of its residues. Homopolymers and 2-3 residue repeats are
//!    low-complexity tracts; predicted-ordered repeats are structured
//!    (skipped unless --include-ordered).
//! 3. Repeats with two complete units and an ELM class in phase with the
//!    unit are ELM cassettes: aligned units, motif placement (periodic,
//!    degenerate, unit variant, unit-specific, scattered), unit subtypes,
//!    composite units, a cartoon, and groups of cassettes sharing a unit.
//!    Other repeats are plain repeats (--all-repeats analyses them too).
//! 4. Coiled coils, with modification sites by heptad position.
//! 5. Motif clusters (landing strips) calibrated on block shuffles, related
//!    to the repeats, and co-clustering of classes.
//! 6. Motif-anchored arrays: dense strips not explained by a repeat, with
//!    their spacing and whether the flanking sequence and the structural
//!    context repeat across the copies.
//! 7. The architecture: an end-to-end schematic and a linear summary.

use melm::assign::{Assigner, Filters, Regions};
use melm::cassettes::{self, AlignSettings, MotifInCassette, MotifKind, UnitTypes};
use melm::clusters::{best_cluster, sites, Cluster, Site};
use melm::library::{default_library_path, Library};
use melm::repeats::{self, block_shuffle, periodogram, Matrix, Settings};
use melm::stats::{self, PatternModel, Rng, Sig};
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
/// Block shuffles for clusters: --shuffles at first (49), tenfold more
/// while any candidate is extreme, up to this many, then extrapolated
const CLUSTER_MAX_SHUFFLES: usize = 999;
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
/// periods are within 25%) are the same group
const GROUP_SIMILARITY: f64 = 0.5;
/// Seeds come from the periodogram at this fraction of its threshold
const SEED_FRACTION: f32 = 0.8;
/// Seeds are grown by gapped alignment up to this many periods each side
const GROW_REACH: usize = 3;
/// Gapped alignment test of each grown seed: 20 shuffles, tenfold more
/// while extreme, up to this many, then the tail extrapolated
const GAPPED_SHUFFLES: usize = 20;
/// Shuffles per candidate period when choosing a seed's period
const PERIOD_SCREEN_SHUFFLES: usize = 20;
const GAPPED_MAX_SHUFFLES: usize = 500;
/// Alignment work (residues x period) allowed per gapped test: long-period
/// candidates draw fewer shuffles and lean on the extrapolated tail
const GAPPED_WORK: usize = 2_000_000;

fn gapped_max(residues: usize, period: usize) -> usize {
    (GAPPED_WORK / (residues * period).max(1)).clamp(2 * stats::ENOUGH, GAPPED_MAX_SHUFFLES)
}
/// Seeds go on to pass 2 at this p (permissive); the run's FDR decides
const REPEAT_PREFILTER_P: f64 = 0.05;
/// Calls are made at this false discovery rate in every family of tests
const FDR: f64 = 0.05;
/// Unit subtypes go on to pass 2 (and a grown alignment is prepared) at
/// this p; the run's FDR decides
const SUBTYPE_PREFILTER_P: f64 = 0.05;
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
    /// Search space for E-values and the false discovery rate: a number of
    /// sequences, as HMMER's -Z (by default the sequences in the run)
    search_space: Option<usize>,
    /// Most scrambles per charge test before the tail is extrapolated
    max_scrambles: usize,
    /// Report the motif phase statistics (off by default: see render)
    motif_stats: bool,
    input: String,
}

fn parse_args(args: Vec<String>) -> Options {
    let mut o = Options {
        library: default_library_path(),
        disorder: None,
        shuffles: 49,
        threshold: None,
        tsv: None,
        json: None,
        include_ordered: false,
        all_repeats: false,
        search_space: None,
        max_scrambles: CHARGE_MAX_SCRAMBLES,
        motif_stats: false,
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
            "--motif-stats" => o.motif_stats = true,
            "--max-scrambles" => {
                o.max_scrambles = value(i).parse().expect("--max-scrambles N");
                i += 1;
            }
            "-Z" | "--search-space" => {
                o.search_space = Some(value(i).parse().expect("-Z N (number of sequences)"));
                i += 1;
            }
            other => o.input = other.to_string(),
        }
        i += 1;
    }
    if o.input.is_empty() {
        eprintln!("usage: ostinato PROTEINS.fasta [--library FILE] [--disorder SCORES.tsv] [--shuffles N] [--threshold Z] [--tsv DIR] [--json DIR] [--include-ordered] [--all-repeats] [-Z N] [--max-scrambles N] [--motif-stats]");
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
    /// Group letter and occurrence, e.g. A2 for the second cassette of group A
    label: String,
    /// Carries ELM motifs (in phase with the unit, or beyond chance)
    elm_bearing: bool,
    /// z of the gapped alignment score against shuffles of the residues
    gapped_z: f64,
    /// Given the full cassette analysis (ELM-bearing, or --all-repeats)
    analysed: bool,
    /// The unit is made of sub-units in a regular pattern of subtypes
    composite: Option<Composite>,
    /// Unit subtypes (significant or not), in an irregular order if `composite` is None
    types: Option<UnitTypes>,
    /// Repeat acceptance: the gapped alignment against shuffles
    repeat: Sig,
    /// Unit subtypes at the base period, and sub-units of the base period
    /// alternating (a composite the periodogram already chose)
    types_sig: Sig,
    composite_sig: Sig,
    /// Pass 1's alternatives, chosen between in pass 2
    alternatives: Option<Alternatives>,
    /// Motif placements in the chosen alignment, each with its phase test
    placements: Vec<(MotifInCassette, f64, Sig)>,
}

/// What pass 1 computes for a repeat, for pass 2 to choose from: the base
/// alignment, and if its units fall into regular subtypes, the alignment
/// grown to the pattern
struct Alternatives {
    base: cassettes::Alignment,
    base_types: Option<UnitTypes>,
    base_motifs: Vec<(MotifInCassette, f64)>,
    subunits: Option<cassettes::SubUnits>,
    grown: Option<Grown>,
}

/// An alignment grown to a composite unit, its subtypes and motifs
type Grown = (
    cassettes::Alignment,
    Option<UnitTypes>,
    Vec<(MotifInCassette, f64)>,
);

/// A unit made of `parts` sub-units of `sub_period` with regular subtypes
struct Composite {
    sub_period: usize,
    parts: usize,
    pattern: String,
    sig: Sig,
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
        self.types.as_ref().filter(|t| {
            self.types_sig.called(FDR) && t.regular.is_none() && self.composite.is_none()
        })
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
    /// The block-shuffle test of the cluster, with its run-wide E and q
    sig: Sig,
}

/// An ELM class held at many sites at variable spacing, where the sequence
/// between sites is not a repeat: a motif-anchored array
struct MotifArray {
    class: String,
    start: usize,
    end: usize,
    sites: Vec<Site>,
    gaps: Vec<usize>,
    spacing: String,
    /// Mean information (bits) of the flank columns, and the chance of as
    /// much at random anchor points in the same stretch
    flank_information: f64,
    flank: Sig,
    /// Flank consensus: 6 residues before, the motif, 6 after
    flank_logo: String,
    /// Sites whose flanks are unlike the others (shown when the flanking
    /// sequence is called as repeated)
    divergent: Vec<usize>,
    /// Fraction of the sites inside repeats
    in_repeats: f64,
    /// Other classes whose array is on mostly the same sites
    same_sites: Vec<String>,
    /// Structural context (propensity tracks around the sites): dispersion
    /// between sites, at random anchors, and p
    structure_dispersion: f64,
    structure_null: f64,
    structure: Sig,
    /// Whether the array is reported (pass 2: its cluster is called, fewer
    /// than half its sites are in repeats, not folded into another class)
    reported: bool,
}

impl MotifArray {
    /// Whether the flanking sequence and the structural context repeat
    /// across the copies (within this protein, not between species)
    fn kind(&self) -> &'static str {
        match (self.flank.called(FDR), self.structure.called(FDR)) {
            (true, true) => "motif, flanking sequence and structural context repeat across copies",
            (false, true) => "motif and structural context repeat across copies, sequence does not",
            (true, false) => {
                "motif and flanking sequence repeat across copies, structural context does not"
            }
            (false, false) => {
                "motif only repeats (flanking sequence and structural context do not)"
            }
        }
    }
}

const FLANK: usize = 6;
/// Charge blocks (Lyons et al. 2023): windows of CHARGE_WINDOW with net
/// charge per residue at least CHARGE_BLOCK in magnitude, merged; disordered regions of at least
/// CHARGE_MIN_REGION residues with at least CHARGE_MIN_FCR charged
const CHARGE_WINDOW: usize = 10;
const CHARGE_BLOCK: f64 = 0.5;
const CHARGE_MIN_REGION: usize = 50;
const CHARGE_MIN_FCR: f64 = 0.1;
/// Charge calls are made at this Benjamini-Hochberg false discovery rate
/// over every disordered region tested in the run
const CHARGE_Q: f64 = 0.05;
/// E-value at which a single region counts as unlikely by chance
const CHARGE_E: f64 = 0.05;
/// Scrambles per test: 200 at first, tenfold more while extreme, up to
/// this many by default (--max-scrambles); beyond that the tail is
/// extrapolated (a conservative bound, so deeper counting keeps power)
const CHARGE_MAX_SCRAMBLES: usize = 1_000_000;
const MIN_ARRAY_SITES: usize = 4;
/// Sites of an array are close: median gap at most this
const MAX_ARRAY_GAP: usize = 30;
/// An array's sites must be far beyond the class's expected matches
/// (Poisson tail p ≤ 1e-5): short patterns that composition alone makes
/// common (S/T-P, RR/KR, SG) cluster weakly everywhere in disorder
const ARRAY_MIN_SCORE: f64 = 5.0;
/// Array tests: random anchors drawn 200 at first, tenfold more while
/// extreme, up to this many, then the tail extrapolated
const ARRAY_FIRST: usize = 200;
const ARRAY_MAX: usize = 20000;

/// Flank columns (FLANK before the start, FLANK after the end) of sites
/// anchored at (start, end): residue indices per column
fn flank_columns(seq: &[u8], anchors: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut cols = vec![Vec::new(); 2 * FLANK];
    for &(start, end) in anchors {
        for k in 0..FLANK {
            if let Some(pos) = start.checked_sub(FLANK - k).filter(|&p| p >= 1) {
                if let Some(a) = residue_index(seq[pos - 1]) {
                    cols[k].push(a);
                }
            }
            let pos = end + 1 + k;
            if pos <= seq.len() {
                if let Some(a) = residue_index(seq[pos - 1]) {
                    cols[FLANK + k].push(a);
                }
            }
        }
    }
    cols
}

fn residue_index(r: u8) -> Option<usize> {
    stats::ALPHABET
        .iter()
        .position(|&a| a == r.to_ascii_uppercase())
}

/// Frequencies of a column with one pseudocount spread over the background
fn column_frequencies(col: &[usize], bg: &[f64; 20]) -> [f64; 20] {
    let mut f = [0.0; 20];
    for &a in col {
        f[a] += 1.0;
    }
    let total = col.len() as f64 + 1.0;
    std::array::from_fn(|a| (f[a] + bg[a]) / total)
}

fn mean_information(cols: &[Vec<usize>], bg: &[f64; 20]) -> f64 {
    cols.iter()
        .map(|col| {
            let f = column_frequencies(col, bg);
            (0..20).map(|a| f[a] * (f[a] / bg[a]).log2()).sum::<f64>()
        })
        .sum::<f64>()
        / cols.len() as f64
}

fn motif_array(
    seq: &[u8],
    dis: &[f64],
    tracks: &[Vec<f64>],
    cl: &ClusterReport,
    rng: &mut Rng,
) -> Option<MotifArray> {
    if cl.sites.len() < MIN_ARRAY_SITES || cl.cluster.score < ARRAY_MIN_SCORE {
        return None;
    }
    // The sites themselves must be in disorder (a cluster spanning folded
    // domains, e.g. transmembrane helices, can pass on its average)
    let disordered_sites = cl
        .sites
        .iter()
        .filter(|s| disorder::fraction_disordered(dis, s.start, s.end) >= 0.5)
        .count();
    if 2 * disordered_sites < cl.sites.len() {
        return None;
    }
    let mut gaps_sorted: Vec<usize> = cl
        .sites
        .windows(2)
        .map(|w| w[1].start - w[0].start)
        .collect();
    gaps_sorted.sort_unstable();
    if gaps_sorted[gaps_sorted.len() / 2] > MAX_ARRAY_GAP {
        return None;
    }
    let bg = stats::global_composition();
    let anchors: Vec<(usize, usize)> = cl.sites.iter().map(|s| (s.start, s.end)).collect();
    let cols = flank_columns(seq, &anchors);
    let observed = mean_information(&cols, &bg);
    // Null: as many anchors placed at random in the same stretch, with the
    // sites' own lengths
    let (lo, hi) = (cl.cluster.start, cl.cluster.end);
    let flank_test = stats::permutation_p(observed, ARRAY_FIRST, ARRAY_MAX, || {
        let random: Vec<(usize, usize)> = cl
            .sites
            .iter()
            .map(|s| {
                let start = lo + rng.below(hi - lo + 1);
                (start, start + (s.end - s.start))
            })
            .collect();
        mean_information(&flank_columns(seq, &random), &bg)
    });
    let flank_p = flank_test.p;
    // Structural context: propensity tracks in 2 bins of 4 residues each
    // side of each site
    let (structure_dispersion, structure_null, structure_test) =
        melm::context::shared(tracks, &anchors, lo, hi, 2, rng, ARRAY_FIRST, ARRAY_MAX);
    let structure_p = structure_test.p;
    // Consensus: a residue at half the column, a pair of like residues at
    // 60%, else x
    let groups: [&[u8]; 6] = [b"DE", b"KR", b"ST", b"NQ", b"ILVM", b"FYW"];
    let letter = |col: &Vec<usize>| -> String {
        let mut counts = [0usize; 20];
        col.iter().for_each(|&a| counts[a] += 1);
        let n = col.len().max(1) as f64;
        let top = (0..20).max_by_key(|&a| counts[a]).unwrap();
        if counts[top] as f64 >= 0.4 * n {
            return (stats::ALPHABET[top] as char).to_string();
        }
        for g in groups {
            let c: usize = g
                .iter()
                .filter_map(|&r| residue_index(r))
                .map(|a| counts[a])
                .sum();
            if c as f64 >= 0.5 * n {
                return format!("[{}]", String::from_utf8_lossy(g));
            }
        }
        "x".to_string()
    };
    let motif_text = {
        let first = &cl.sites[0];
        String::from_utf8_lossy(&seq[first.start - 1..first.end]).to_string()
    };
    let flank_logo = format!(
        "{} {} {}",
        cols[..FLANK].iter().map(letter).collect::<String>(),
        motif_text,
        cols[FLANK..].iter().map(letter).collect::<String>()
    );
    // Divergent: a site's flanks score well below the others against the
    // flank profile
    let profile: Vec<[f64; 20]> = cols.iter().map(|c| column_frequencies(c, &bg)).collect();
    let site_scores: Vec<f64> = anchors
        .iter()
        .map(|&a| {
            flank_columns(seq, &[a])
                .iter()
                .zip(&profile)
                .map(|(col, f)| col.iter().map(|&r| (f[r] / bg[r]).log2()).sum::<f64>())
                .sum()
        })
        .collect();
    let mean = site_scores.iter().sum::<f64>() / site_scores.len() as f64;
    let sd = (site_scores.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
        / site_scores.len() as f64)
        .sqrt();
    let divergent = anchors
        .iter()
        .zip(&site_scores)
        .filter(|(_, &x)| x < mean - 1.5 * sd)
        .map(|(a, _)| a.0)
        .collect();
    let gaps: Vec<usize> = cl
        .sites
        .windows(2)
        .map(|w| w[1].start - w[0].start)
        .collect();
    let g = gaps.iter().map(|&x| x as f64).collect::<Vec<_>>();
    let gm = g.iter().sum::<f64>() / g.len() as f64;
    let gsd = (g.iter().map(|x| (x - gm).powi(2)).sum::<f64>() / g.len() as f64).sqrt();
    let short = gaps.iter().filter(|&&x| x <= 8).count();
    let mut sorted = gaps.clone();
    sorted.sort_unstable();
    let spacing = if gsd / gm <= 0.3 {
        format!("regular, about every {gm:.0}")
    } else if short * 4 >= gaps.len() && short * 4 <= 3 * gaps.len() {
        let long: Vec<usize> = sorted.iter().copied().filter(|&x| x > 8).collect();
        format!(
            "in close runs ({short} gaps of 8 or less) separated by longer gaps (median {})",
            long.get(long.len() / 2).copied().unwrap_or(0)
        )
    } else {
        format!(
            "irregular, gaps {}-{} (median {})",
            sorted[0],
            sorted[sorted.len() - 1],
            sorted[sorted.len() / 2]
        )
    };
    Some(MotifArray {
        class: cl.class.clone(),
        start: cl.cluster.start,
        end: cl.cluster.end,
        sites: cl.sites.clone(),
        gaps,
        spacing,
        flank_information: observed,
        flank: Sig::new(flank_p),
        flank_logo,
        divergent,
        in_repeats: 0.0,
        same_sites: Vec::new(),
        structure_dispersion,
        structure_null,
        structure: Sig::new(structure_p),
        reported: false,
    })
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
    /// Motif-anchored arrays: landing strips not explained by a repeat
    arrays: Vec<MotifArray>,
    /// Charge patterning of each disordered region
    charge_patterns: Vec<melm::charge::ChargePattern>,
    /// Periodic charge patterns (charge alphabet periodogram), with whether
    /// a sequence repeat or tract covers most of them
    charge_repeats: Vec<(repeats::Region, bool)>,
    /// Tests in the repeat family that did not go on (pass 1 prefilter or
    /// overlap resolution), and the same for the cluster family
    repeat_rejected: Vec<Sig>,
    cluster_rejected: Vec<Sig>,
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

/// A test's significance for display: p, E and q
fn sig_text(s: &Sig) -> String {
    format!("p {:.1e}, E {}, q {:.3}", s.p, evalue(s.e), s.q)
}

/// An E-value for display: two decimals down to 0.01, scientific below
fn evalue(e: f64) -> String {
    if e >= 0.01 {
        format!("{e:.2}")
    } else {
        format!("{e:.1e}")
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

pub fn run(args: Vec<String>) {
    let o = parse_args(args);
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
    let charge_matrix = Matrix::charge();
    let nulls = Mutex::new((Vec::new(), Vec::new(), Vec::new()));
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let (mut null, mut heptad_null, mut charge_null) =
                    (Vec::new(), Vec::new(), Vec::new());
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
                        charge_null.extend(
                            periodogram(&s, &charge_matrix, &settings)
                                .best(TOLERANCE, HARMONIC_RATIO, MIN_Z)
                                .iter()
                                .map(|b| b.1 as f64),
                        );
                    }
                }
                let mut n = nulls.lock().unwrap();
                n.0.extend(null);
                n.1.extend(heptad_null);
                n.2.extend(charge_null);
            });
        }
    });
    let (null, mut heptad_null, mut charge_null) = nulls.into_inner().unwrap();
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
    let charge_threshold = (quantile(&mut charge_null, 0.999) as f32).max(MIN_Z);
    eprintln!(
        "Periodicity threshold z = {threshold:.2}; charge periodicity {charge_threshold:.2}; heptad threshold {heptad_threshold:.2}; disorder from {}",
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
                        charge_threshold,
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
    // Run-wide significance. Every call is made at a false discovery rate
    // within its family of tests, with E-values over the search space (the
    // sequences in this run, or -Z sequences as in HMMER).
    let sequences = records.len();
    let z = o.search_space;
    let mut summary: Vec<(&str, usize, usize, usize)> = Vec::new();
    let mut family = |label: &'static str, mut sigs: Vec<&mut Sig>| {
        stats::assign_family(&mut sigs, sequences, z);
        let called = sigs.iter().filter(|s| s.called(FDR)).count();
        let e = sigs.iter().filter(|s| s.e <= CHARGE_E).count();
        summary.push((label, sigs.len(), called, e));
    };
    // Stage A: families that don't depend on other calls
    family(
        "repeats (gapped alignment)",
        reports
            .iter_mut()
            .flat_map(|(_, r)| {
                r.cassettes
                    .iter_mut()
                    .map(|c| &mut c.repeat)
                    .chain(r.repeat_rejected.iter_mut())
            })
            .collect(),
    );
    family(
        "unit subtypes",
        reports
            .iter_mut()
            .flat_map(|(_, r)| {
                r.cassettes
                    .iter_mut()
                    .filter(|c| {
                        c.alternatives
                            .as_ref()
                            .is_some_and(|a| a.base_types.is_some())
                    })
                    .map(|c| &mut c.types_sig)
            })
            .collect(),
    );
    family(
        "composite units",
        reports
            .iter_mut()
            .flat_map(|(_, r)| {
                r.cassettes
                    .iter_mut()
                    .filter(|c| {
                        c.alternatives
                            .as_ref()
                            .is_some_and(|a| a.subunits.is_some())
                    })
                    .map(|c| &mut c.composite_sig)
            })
            .collect(),
    );
    family(
        "motif clusters (block shuffles)",
        reports
            .iter_mut()
            .flat_map(|(_, r)| {
                r.clusters
                    .iter_mut()
                    .map(|c| &mut c.sig)
                    .chain(r.cluster_rejected.iter_mut())
            })
            .collect(),
    );
    family(
        "array flanking sequence",
        reports
            .iter_mut()
            .flat_map(|(_, r)| r.arrays.iter_mut().map(|a| &mut a.flank))
            .collect(),
    );
    family(
        "array structural context",
        reports
            .iter_mut()
            .flat_map(|(_, r)| r.arrays.iter_mut().map(|a| &mut a.structure))
            .collect(),
    );
    // Charge: two families, held as plain fields on the patterns
    let mut blocks: Vec<Sig> = Vec::new();
    let mut arranged: Vec<Sig> = Vec::new();
    for (_, r) in reports.iter() {
        for p in &r.charge_patterns {
            blocks.push(Sig::new(p.blocks_p));
            arranged.push(Sig::new(p.arrangement_p()));
        }
    }
    family("charge blocks clustered", blocks.iter_mut().collect());
    family(
        "charge blocks arranged (acidic/basic)",
        arranged.iter_mut().collect(),
    );
    let mut k = 0;
    for (_, r) in reports.iter_mut() {
        for p in r.charge_patterns.iter_mut() {
            p.blocks_e = blocks[k].e;
            p.blocks_q = blocks[k].q;
            p.arrangement_e = arranged[k].e;
            p.arrangement_q = arranged[k].q;
            k += 1;
        }
    }
    // Pass 2a: drop repeats not called, choose alignments, place motifs
    for (_, r) in reports.iter_mut() {
        choose(r);
    }
    // Stage B (optional): the phase family, over the chosen placements.
    // Not a criterion for anything: see render's caveat.
    if o.motif_stats {
        family(
            "motif phase in cassettes (descriptive)",
            reports
                .iter_mut()
                .flat_map(|(_, r)| {
                    r.cassettes.iter_mut().flat_map(|c| {
                        c.placements
                            .iter_mut()
                            .filter(|p| p.0.testable())
                            .map(|p| &mut p.2)
                    })
                })
                .collect(),
        );
    }
    // Pass 2b: every decision that follows from the calls
    for (k, r) in reports.iter_mut() {
        finalize(r, records[*k].sequence.as_bytes(), &matrix, &o);
    }
    eprintln!(
        "Search space: {}; calls at FDR {FDR} (E <= {CHARGE_E} in brackets):",
        z.map_or(format!("{sequences} sequences (this run)"), |z| format!(
            "{z} sequences (-Z)"
        ))
    );
    for (label, tests, called, e) in &summary {
        eprintln!("  {label:<40} {tests:>6} tests, {called:>5} called ({e})");
    }

    for (_, r) in &reports {
        print!("{}", render(r, o.motif_stats));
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
    charge_threshold: f32,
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
    // Isoforms share an entry name: keep their isoform number (A4_HUMAN-2)
    // so report ids and output files stay unique
    let name = match accession.rsplit_once('-') {
        Some((_, isoform))
            if !isoform.is_empty() && isoform.bytes().all(|b| b.is_ascii_digit()) =>
        {
            format!("{name}-{isoform}")
        }
        _ => name,
    };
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
        arrays: Vec::new(),
        charge_patterns: Vec::new(),
        charge_repeats: Vec::new(),
        repeat_rejected: Vec::new(),
        cluster_rejected: Vec::new(),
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
    let site_classes: std::collections::HashSet<&str> =
        site_spans.keys().map(|c| c.as_str()).collect();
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

    // A class's expected matches over first..=last (1-based): under the
    // protein's composition, and under that stretch's own composition
    let expected_in = |class: &str,
                       first: usize,
                       last: usize,
                       cumulative_for: &mut CumulativeFor,
                       cache: &mut HashMap<String, stats::ModelCache>|
     -> (f64, f64) {
        let cum = cumulative_for(class, cache);
        let expected = cum[last] - cum[first - 1];
        let model = &models[class];
        let mc = cache
            .entry(class.to_string())
            .or_insert_with(|| model.cache());
        let local_composition = stats::composition(&seq[first - 1..last], global, 20.0);
        (
            expected,
            model.expected_matches(mc, &local_composition, last - first + 1),
        )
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
        out.sort_by(
            |a: &(String, usize, char, String), b: &(String, usize, char, String)| {
                a.1.cmp(&b.1).then(a.0.cmp(&b.0))
            },
        );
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
    // Repeats: the ungapped periodogram, at a lowered threshold, proposes
    // seeds; each is grown by gapped alignment (units may differ in length)
    // and kept if its gapped alignment beats shuffles of its residues
    let p = periodogram(seq, matrix, settings);
    let best = p.best(TOLERANCE, HARMONIC_RATIO, MIN_Z);
    let align_settings = AlignSettings::default();
    let mut rng = Rng::new(
        accession
            .bytes()
            .fold(7u64, |h, b| h.wrapping_mul(31).wrapping_add(b as u64)),
    );
    let mut candidates: Vec<(repeats::Region, f64, Sig)> = Vec::new();
    for seed in repeats::regions(&p, &best, threshold * SEED_FRACTION, 5, TOLERANCE) {
        let residues = &seq[seed.start - 1..seed.end];
        // Tracts: shuffling a homopolymer changes nothing, so they're taken
        // straight from the periodogram at the full threshold
        if let Some(tract) = low_complexity(seed.start, residues, seed.period) {
            if seed.max_z >= threshold
                && !report
                    .tracts
                    .iter()
                    .any(|t| t.start <= tract.end && tract.start <= t.end)
            {
                report.tracts.push(tract);
            }
            continue;
        }
        // Unit lengths vary, so the periodogram's period is a guess: try
        // periods within 25% of it and keep the one whose gapped alignment
        // beats shuffles most (quick screen, then a full test)
        let low = ((seed.period as f64 * 0.75).floor() as usize).max(4);
        let high = (seed.period as f64 * 1.25).ceil() as usize;
        // Choose the period on the seed region itself, so every candidate
        // is judged on the same residues (growing first would favour the
        // period that happened to grow furthest), then grow at it
        let seed_residues = &seq[seed.start - 1..seed.end];
        let mut best_period: Option<(usize, f64)> = None;
        // Periods 5% apart (every period for short ones), plus the seed's
        let step = (seed.period / 20).max(1);
        let mut periods: Vec<usize> = (low..=high).step_by(step).collect();
        if !periods.contains(&seed.period) {
            periods.push(seed.period);
        }
        let tried = periods.len();
        for period in periods {
            if (seed_residues.len() as f64) < 1.5 * period as f64 {
                continue;
            }
            // Screened on its own random stream, so the choice of period
            // doesn't drift with how many draws other tests took
            let mut screen = Rng::new(
                (seed.start as u64) << 32 ^ (period as u64) << 16 ^ record.sequence.len() as u64,
            );
            let z = cassettes::gapped_z(
                seed_residues,
                period,
                matrix,
                &align_settings,
                &mut screen,
                PERIOD_SCREEN_SHUFFLES,
            );
            if std::env::var_os("MELM_DEBUG").is_some() {
                eprintln!("  screen p{period} {}-{} z {z:.1}", seed.start, seed.end);
            }
            // The seed's own period wins unless another is clearly better
            let z_rank = if period == seed.period { z + 1.0 } else { z };
            if best_period.map_or(true, |b| z_rank > b.1) {
                best_period = Some((period, z_rank));
            }
        }
        let Some((period, _)) = best_period else {
            continue;
        };
        let (start, end) = cassettes::grow(
            seq,
            1,
            len,
            (seed.start, seed.end),
            period,
            GROW_REACH,
            matrix,
            &align_settings,
        )
        .unwrap_or((seed.start, seed.end));
        // Growth only extends: the seed itself is evidence of a repeat
        let (start, end) = (start.min(seed.start), end.max(seed.end));
        let Some(test) = cassettes::gapped_test(
            &seq[start - 1..end],
            period,
            matrix,
            &align_settings,
            &mut rng,
            GAPPED_SHUFFLES,
            gapped_max(end - start + 1, period),
        ) else {
            continue;
        };
        // The best of the periods tried: Bonferroni for the choice
        let sig = Sig::new((test.p.p * tried as f64).min(1.0));
        if std::env::var_os("MELM_DEBUG").is_some() {
            eprintln!(
                "{name} seed {}-{} p{} z{:.1} -> grown {start}-{end} p{period} gapped z {:.1} p {:.2e}",
                seed.start, seed.end, seed.period, seed.max_z, test.z, sig.p
            );
        }
        // Every seed tested is a test in the repeat family; candidates go on
        // (permissively) to pass 2, which calls them at the run's FDR
        if sig.p <= REPEAT_PREFILTER_P {
            candidates.push((
                repeats::Region {
                    start,
                    end,
                    period,
                    max_z: seed.max_z,
                },
                test.z,
                sig,
            ));
        } else {
            report.repeat_rejected.push(sig);
        }
    }
    // Overlapping candidates: the higher gapped z wins, except that one of a
    // similar period (within 30%) is merged in when the union scores at
    // least as well (one array whose seeds were split by length variants)
    candidates.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    let mut accepted: Vec<(repeats::Region, f64, Sig)> = Vec::new();
    for (r, z, sig) in candidates {
        let shared = |a: &repeats::Region| {
            (r.end.min(a.end) as i64 - r.start.max(a.start) as i64 + 1).max(0) as f64
        };
        let Some(k) = accepted.iter().position(|(a, _, _)| {
            shared(a) > 0.2 * (r.end - r.start + 1).min(a.end - a.start + 1) as f64
        }) else {
            accepted.push((r, z, sig));
            continue;
        };
        // Overlapping a better candidate: tested, not kept on its own
        report.repeat_rejected.push(sig);
        let a = &accepted[k].0;
        let ratio = r.period.max(a.period) as f64 / r.period.min(a.period) as f64;
        if ratio <= 1.3 {
            let (start, end) = (a.start.min(r.start), a.end.max(r.end));
            if (start, end) != (a.start, a.end) {
                let union = cassettes::gapped_test(
                    &seq[start - 1..end],
                    a.period,
                    matrix,
                    &align_settings,
                    &mut rng,
                    GAPPED_SHUFFLES,
                    gapped_max(end - start + 1, a.period),
                );
                if let Some(u) = union.filter(|u| u.z >= accepted[k].1) {
                    let max_z = a.max_z.max(r.max_z);
                    // The union keeps the better of the two p-values' tests
                    let sig = Sig::new(u.p.p.max(accepted[k].2.p.min(sig.p)));
                    accepted[k] = (
                        repeats::Region {
                            start,
                            end,
                            period: a.period,
                            max_z,
                        },
                        u.z,
                        sig,
                    );
                }
            }
        }
    }
    // A merge can make accepted regions overlap: keep the better of any pair
    accepted.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    let mut kept: Vec<(repeats::Region, f64, Sig)> = Vec::new();
    for (r, z, sig) in accepted {
        let shared = |a: &repeats::Region| {
            (r.end.min(a.end) as i64 - r.start.max(a.start) as i64 + 1).max(0) as f64
        };
        if !kept.iter().any(|(a, _, _)| {
            shared(a) > 0.2 * (r.end - r.start + 1).min(a.end - a.start + 1) as f64
        }) {
            kept.push((r, z, sig));
        } else {
            report.repeat_rejected.push(sig);
        }
    }
    // Small overlaps between neighbours are split at their midpoint
    kept.sort_by_key(|a| a.0.start);
    for k in 1..kept.len() {
        let (prev_end, next_start) = (kept[k - 1].0.end, kept[k].0.start);
        if next_start <= prev_end {
            let mid = (next_start + prev_end) / 2;
            kept[k - 1].0.end = mid;
            kept[k].0.start = mid + 1;
        }
    }
    let mut accepted = kept;
    accepted.sort_by_key(|a| a.0.start);
    for (region, gapped, repeat_sig) in accepted {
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
            gapped_z: gapped,
            composite: None,
            types: None,
            repeat: repeat_sig,
            types_sig: Sig::default(),
            composite_sig: Sig::default(),
            alternatives: None,
            placements: Vec::new(),
        };
        if kind == CassetteKind::Structured && !o.include_ordered {
            report.cassettes.push(c);
            continue;
        }
        if kind == CassetteKind::CoiledCoil {
            c.heptad_sites = heptad_sites(region.start, region.end, register);
        }
        // Pass 1: the base alignment, and if its units fall into a regular
        // pattern of subtypes, the alignment grown to the pattern; unit
        // subtypes and sub-units tested; motifs placed in each. Pass 2
        // chooses from run-wide calls.
        if let Some(base) = cassettes::align(
            residues,
            region.start,
            region.period,
            matrix,
            &AlignSettings::default(),
        ) {
            let base_types = cassettes::unit_types(&base, residues);
            let grown = base_types
                .as_ref()
                .filter(|t| t.p <= SUBTYPE_PREFILTER_P)
                .and_then(|t| t.regular)
                .and_then(|m| {
                    cassettes::align(
                        residues,
                        region.start,
                        m * region.period,
                        matrix,
                        &AlignSettings::default(),
                    )
                })
                .map(|g| {
                    let types = cassettes::unit_types(&g, residues);
                    let motifs = place_motifs(
                        &g,
                        seq,
                        &site_spans,
                        &consensus_matches(assigner, caches, &g, &site_classes),
                        &mut |c: &str, first: usize, last: usize| {
                            expected_in(c, first, last, &mut cumulative_for, model_caches)
                        },
                    );
                    (g, types, motifs)
                });
            let subunits = cassettes::sub_units(
                residues,
                region.start,
                region.period,
                matrix,
                &AlignSettings::default(),
            );
            c.types_sig = base_types
                .as_ref()
                .map_or(Sig::default(), |t| Sig::new(t.p));
            c.composite_sig = subunits
                .as_ref()
                .map_or(Sig::default(), |su| Sig::new(su.alternation.p));
            let base_motifs = place_motifs(
                &base,
                seq,
                &site_spans,
                &consensus_matches(assigner, caches, &base, &site_classes),
                &mut |c: &str, first: usize, last: usize| {
                    expected_in(c, first, last, &mut cumulative_for, model_caches)
                },
            );
            c.alternatives = Some(Alternatives {
                base,
                base_types,
                base_motifs,
                subunits,
                grown,
            });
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
    // In a fixed order, so the random streams below are reproducible
    observed.sort_by(|a, b| a.0.cmp(&b.0));
    // Block shuffles of the whole protein, shared by every class: 49 at
    // first, tenfold more while any candidate is still extreme, then each
    // class's tail extrapolated past the draws
    let mut null: HashMap<&str, Vec<f64>> = observed
        .iter()
        .map(|(c, _, _)| (c.as_str(), Vec::new()))
        .collect();
    let mut rng = Rng::new(record.sequence.len() as u64 * 7919 + 1);
    let mut target = o.shuffles.max(1) as usize;
    let mut drawn = 0usize;
    // Only the candidate classes need re-matching in the shuffles
    let wanted: std::collections::HashSet<&str> =
        observed.iter().map(|(c, _, _)| c.as_str()).collect();
    while !observed.is_empty() {
        while drawn < target {
            let shuffled = block_shuffle(seq, BLOCK, &mut rng);
            let text = String::from_utf8_lossy(&shuffled);
            let mut sb: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
            for a in assigner.assign_only(caches, &text, &Regions::default(), &wanted) {
                sb.entry(a.elm).or_default().push((a.start, a.end));
            }
            for (class, _, _) in &observed {
                let score = sb
                    .get(class)
                    .map(|m| sites(m))
                    .filter(|s| s.len() >= MIN_CLUSTER_SITES)
                    .and_then(|s| {
                        let cum = cumulative_for(class, model_caches);
                        best_cluster(&s, &cum, MIN_CLUSTER_SITES, MAX_SPAN)
                    })
                    .map_or(0.0, |b| b.score);
                null.get_mut(class.as_str()).unwrap().push(score);
            }
            drawn += 1;
        }
        let unresolved = observed.iter().any(|(class, cl, _)| {
            null[class.as_str()]
                .iter()
                .filter(|&&v| v >= cl.score)
                .count()
                < stats::ENOUGH
        });
        if !unresolved || target >= CLUSTER_MAX_SHUFFLES {
            break;
        }
        target = (target * 10 + 9).min(CLUSTER_MAX_SHUFFLES);
    }
    for (class, cl, class_sites) in &observed {
        let p_block = stats::chord_tail(&null[class.as_str()], cl.score, stats::ENOUGH);
        let sig = Sig::new(p_block);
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
            // Tested, but in folded sequence: not a candidate
            report.cluster_rejected.push(sig);
            continue;
        }
        report.clusters.push(ClusterReport {
            class: class.clone(),
            cluster: cl.clone(),
            sites: class_sites[cl.first..=cl.last].to_vec(),
            p_block,
            disorder: dfrac,
            relation: String::new(),
            cassette: None,
            spacing_periods: None,
            sig,
        });
    }
    report.clusters.sort_by(|a, b| {
        b.cluster
            .score
            .partial_cmp(&a.cluster.score)
            .unwrap()
            .then(a.class.cmp(&b.class))
            .then(a.cluster.start.cmp(&b.cluster.start))
    });

    // Motif-anchored arrays: tested for every candidate cluster; pass 2
    // reports those whose cluster is called and that repeats don't explain
    let mut array_rng = Rng::new(rng.next_u64());
    let tracks = melm::context::tracks(seq, &dis);
    report.arrays = report
        .clusters
        .iter()
        .filter_map(|cl| motif_array(seq, &dis, &tracks, cl, &mut array_rng))
        .collect();

    // Charge patterning: blocks and their alternation in each disordered
    // region, and periodic charge patterns
    for (a, b) in melm::charge::disordered_regions(&dis, CHARGE_MIN_REGION, 10) {
        let p = melm::charge::pattern(
            seq,
            a,
            b,
            CHARGE_WINDOW,
            CHARGE_BLOCK,
            &mut array_rng,
            200,
            o.max_scrambles.max(200),
        );
        if p.fcr >= CHARGE_MIN_FCR {
            report.charge_patterns.push(p);
        }
    }
    let charge_periodogram = periodogram(seq, &Matrix::charge(), settings);
    let charge_best = charge_periodogram.best(TOLERANCE, HARMONIC_RATIO, MIN_Z);
    for r in repeats::regions(
        &charge_periodogram,
        &charge_best,
        charge_threshold,
        5,
        TOLERANCE,
    ) {
        // Whether a sequence repeat covers it is settled in pass 2
        report.charge_repeats.push((r, false));
    }

    report.disorder_track = dis;
    let _ = library;
    report
}

/// A class's cumulative expected matches along the protein
type CumulativeFor<'a> =
    dyn FnMut(&str, &mut HashMap<String, stats::ModelCache>) -> std::rc::Rc<Vec<f64>> + 'a;

/// Pass 2a, after the run-wide calls on repeats, unit subtypes and
/// sub-units: drop repeats not called, choose each cassette's alignment
/// (grown to a composite unit when its subtypes are called and regular),
/// and attach a phase test to each motif placement
fn choose(report: &mut ProteinReport) {
    report.cassettes.retain(|c| c.repeat.called(FDR));
    for c in report.cassettes.iter_mut() {
        let Some(alt) = c.alternatives.take() else {
            continue;
        };
        let regular = alt.base_types.as_ref().and_then(|t| t.regular);
        let motifs = match (regular, alt.grown) {
            (Some(parts), Some((grown, grown_types, grown_motifs))) if c.types_sig.called(FDR) => {
                let t = alt.base_types.as_ref().unwrap();
                c.composite = Some(Composite {
                    sub_period: alt.base.period,
                    parts,
                    pattern: t.pattern.clone(),
                    sig: c.types_sig,
                    grown: true,
                });
                c.period = grown.period;
                c.types = grown_types;
                c.alignment = Some(grown);
                grown_motifs
            }
            _ => {
                if c.composite_sig.called(FDR) {
                    c.composite = alt.subunits.as_ref().map(|su| Composite {
                        sub_period: su.sub_period,
                        parts: su.alternation.k,
                        pattern: su.alternation.pattern.clone(),
                        sig: c.composite_sig,
                        grown: false,
                    });
                }
                c.period = alt.base.period;
                c.types = alt.base_types;
                c.alignment = Some(alt.base);
                alt.base_motifs
            }
        };
        c.placements = motifs
            .into_iter()
            .map(|(m, e)| {
                let sig = Sig::new(if m.testable() { m.phase_p } else { 1.0 });
                (m, e, sig)
            })
            .collect();
    }
}

/// Pass 2b, after the run-wide phase calls: motif kinds, the ELM cassette
/// criterion, labels, cluster calls and their relations to the repeats,
/// arrays, co-clustering and groups
fn finalize(report: &mut ProteinReport, seq: &[u8], matrix: &Matrix, o: &Options) {
    let name = report.name.clone();
    let mut plain = 0;
    for (k, c) in report.cassettes.iter_mut().enumerate() {
        c.id = format!("{name}:C{}", k + 1);
        if let Some(alignment) = &c.alignment {
            let mut elm_bearing = false;
            let mut motifs = Vec::new();
            for (m, expected, _) in c.placements.iter_mut() {
                // Kinds come from the motif's history against the consensus
                // unit (set when placed); the optional phase statistics
                // don't change them
                elm_bearing |= matches!(
                    m.kind,
                    MotifKind::Periodic | MotifKind::Degenerate | MotifKind::Variant
                );
                // Keep what's informative: motifs in phase with the unit, and
                // one-offs or scattered sites that chance doesn't explain
                let surprising = melm::clusters::ln_poisson_upper_tail(m.sites.len(), *expected)
                    < (0.05f64).ln();
                let keep = match m.kind {
                    MotifKind::Periodic | MotifKind::Degenerate | MotifKind::Variant => true,
                    MotifKind::UnitSpecific => *expected < 0.2 || surprising,
                    MotifKind::Scattered => surprising,
                    MotifKind::Throughout => true,
                };
                if keep {
                    motifs.push((m.clone(), *expected));
                }
            }
            motifs.sort_by(|a, b| {
                let rank = |m: &MotifInCassette| match m.kind {
                    MotifKind::Periodic => 0,
                    MotifKind::Degenerate => 1,
                    MotifKind::Variant => 2,
                    MotifKind::UnitSpecific => 3,
                    MotifKind::Scattered => 4,
                    MotifKind::Throughout => 5,
                };
                rank(&a.0)
                    .cmp(&rank(&b.0))
                    .then(a.0.phase_p.partial_cmp(&b.0.phase_p).unwrap())
                    .then(a.0.class.cmp(&b.0.class))
            });
            let shown: Vec<MotifInCassette> = motifs.iter().map(|m| m.0.clone()).collect();
            c.cartoon = cassettes::cartoon(alignment, seq, &shown, 40);
            c.motifs = motifs;
            c.elm_bearing = elm_bearing && alignment.full_units() >= 2;
        }
        // Repeats without an in-phase ELM class are reported as plain
        // repeats: no motif table, groups or subtypes
        c.analysed = c.elm_bearing || (o.all_repeats && c.alignment.is_some());
        if !c.analysed && c.kind != CassetteKind::Structured {
            c.composite = None;
            c.types = None;
            c.cartoon.clear();
            plain += 1;
            c.label = format!("r{plain}");
        }
    }

    // Clusters called at the run's FDR, related to the repeats
    report.clusters.retain(|cl| cl.sig.called(FDR));
    for cl in report.clusters.iter_mut() {
        let mut relation = "landing strip, no sequence repeat".to_string();
        let span = (cl.cluster.end - cl.cluster.start + 1) as f64;
        let contained: Vec<String> = report
            .cassettes
            .iter()
            .filter(|c| {
                (c.kind != CassetteKind::Structured || o.include_ordered)
                    && c.start >= cl.cluster.start
                    && c.end <= cl.cluster.end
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
                    (cl.cluster.end.min(c.end) as f64 - cl.cluster.start.max(c.start) as f64 + 1.0)
                        .max(0.0)
                        / span,
                )
            })
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
        {
            if overlap >= 0.2 {
                cl.cassette = Some(c.id.clone());
                cl.spacing_periods = Some(cl.cluster.mean_spacing / c.period as f64);
                let in_phase = c
                    .motifs
                    .iter()
                    .find(|m| m.0.class == cl.class)
                    .map(|m| m.0.kind);
                relation = match in_phase {
                    Some(MotifKind::Periodic) if overlap >= 0.5 => {
                        format!("in cassette, in phase ({:.0}% inside)", overlap * 100.0)
                    }
                    Some(MotifKind::Degenerate) if overlap >= 0.5 => {
                        format!(
                            "in cassette, in phase in some units ({:.0}% inside)",
                            overlap * 100.0
                        )
                    }
                    Some(MotifKind::Variant) if overlap >= 0.5 => {
                        format!(
                            "in cassette, in phase in a unit variant ({:.0}% inside)",
                            overlap * 100.0
                        )
                    }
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
        cl.relation = relation;
    }
    for cc in report.coiled_coils.iter_mut() {
        cc.clusters = report
            .clusters
            .iter()
            .filter(|cl| cl.cluster.start <= cc.end && cc.start <= cl.cluster.end)
            .map(|cl| format!("{} {}-{}", cl.class, cl.cluster.start, cl.cluster.end))
            .collect();
    }

    // Arrays: their cluster called, and not explained by the repeats
    for a in report.arrays.iter_mut() {
        let called = report.clusters.iter().any(|cl| {
            cl.class == a.class && cl.cluster.start == a.start && cl.cluster.end == a.end
        });
        a.in_repeats = a
            .sites
            .iter()
            .filter(|s| {
                report.cassettes.iter().any(|c| {
                    c.kind != CassetteKind::Structured && c.start <= s.start && s.end <= c.end
                })
            })
            .count() as f64
            / a.sites.len().max(1) as f64;
        a.reported = called && a.in_repeats < 0.5;
    }
    report.arrays.retain(|a| a.reported);
    // Classes whose patterns match the same residues: one array, listed once
    let mut k = 0;
    while k < report.arrays.len() {
        let mut j = k + 1;
        while j < report.arrays.len() {
            let (a, b) = (&report.arrays[k], &report.arrays[j]);
            let shared = b
                .sites
                .iter()
                .filter(|s| a.sites.iter().any(|t| s.start <= t.end && t.start <= s.end))
                .count();
            if 2 * shared >= b.sites.len().min(a.sites.len())
                && b.start <= a.end
                && a.start <= b.end
            {
                let b = report.arrays.remove(j);
                report.arrays[k].same_sites.push(b.class);
            } else {
                j += 1;
            }
        }
        k += 1;
    }

    // Periodic charge: does a sequence repeat or tract cover it?
    for (r, sequence_repeat) in report.charge_repeats.iter_mut() {
        let covered = (r.start..=r.end)
            .filter(|&pos| {
                report
                    .cassettes
                    .iter()
                    .any(|c| c.start <= pos && pos <= c.end)
                    || report.tracts.iter().any(|t| t.start <= pos && pos <= t.end)
            })
            .count();
        *sequence_repeat = 2 * covered > r.end - r.start;
    }

    // Co-clustering: overlapping clusters of different classes, split by
    // whether their sites share residues (overlapping patterns) or not
    report.coclusters.clear();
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
    assign_groups(report, matrix);
}

/// Place every ELM class with sites in an aligned cassette, with the class's
/// expected sites over the cassette
fn place_motifs(
    alignment: &cassettes::Alignment,
    seq: &[u8],
    site_spans: &HashMap<String, Vec<(usize, usize)>>,
    consensus: &HashMap<String, Vec<usize>>,
    expected: &mut dyn FnMut(&str, usize, usize) -> (f64, f64),
) -> Vec<(MotifInCassette, f64)> {
    let mut out = Vec::new();
    let (Some(first), Some(last)) = (alignment.units.first(), alignment.units.last()) else {
        return out;
    };
    let (first, last) = (first.start, last.end);
    let mut classes: Vec<&String> = site_spans.keys().collect();
    classes.sort();
    for class in classes {
        // The phase test's null rate: the class's expected matches under
        // the cassette's own composition (or the protein's, if higher), so
        // a composition-rich repeat isn't credited for motifs its
        // composition makes common
        let (expected, local) = expected(class, first, last);
        let rate = expected.max(local);
        let Some(mut m) = cassettes::motif_in_cassette(class, &site_spans[class], alignment, rate)
        else {
            continue;
        };
        // Against the consensus unit: inherited, lost, gained
        let columns = consensus.get(class.as_str()).cloned().unwrap_or_default();
        let history = cassettes::history(&m, alignment, seq, &columns);
        m.classify(history);
        out.push((m, expected));
    }
    out
}

/// Where each class matches the consensus unit, as columns: the consensus
/// is read twice so motifs spanning the end of the unit count
fn consensus_matches(
    assigner: &Assigner,
    caches: &mut melm::assign::Caches,
    alignment: &cassettes::Alignment,
    classes: &std::collections::HashSet<&str>,
) -> HashMap<String, Vec<usize>> {
    let unit: String = alignment
        .columns
        .iter()
        .map(|c| c.consensus as char)
        .collect();
    let twice = format!("{unit}{unit}");
    let mut out: HashMap<String, Vec<usize>> = HashMap::new();
    for a in assigner.assign_only(caches, &twice, &Regions::default(), classes) {
        let start = a.start - 1;
        if start < alignment.period {
            let columns = out.entry(a.elm).or_default();
            if !columns.contains(&start) {
                columns.push(start);
            }
        }
    }
    out
}

/// Group a protein's aligned cassettes into groups by unit profile
/// similarity and label them A1, B1, A2, ... in sequence order
fn assign_groups(report: &mut ProteinReport, matrix: &Matrix) {
    let aligned: Vec<usize> = (0..report.cassettes.len())
        .filter(|&i| report.cassettes[i].alignment.is_some() && report.cassettes[i].analysed)
        .collect();
    let mut group: Vec<usize> = (0..report.cassettes.len()).collect();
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
            if sim >= GROUP_SIMILARITY {
                let (ri, rj) = (root(&mut group, i), root(&mut group, j));
                group[ri.max(rj)] = ri.min(rj);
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
                // Only other groups: within its own group a subtype is
                // like the other cassettes by construction
                if root(&mut group, i) == root(&mut group, j) {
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
                if sim >= GROUP_SIMILARITY {
                    report.subtype_matches.push((i, k, j, sim));
                }
            }
        }
    }
    let mut letters: HashMap<usize, (char, usize)> = HashMap::new();
    for &i in &aligned {
        let r = root(&mut group, i);
        let next = (b'A' + letters.len().min(25) as u8) as char;
        let e = letters.entry(r).or_insert((next, 0));
        e.1 += 1;
        report.cassettes[i].label = format!("{}{}", e.0, e.1);
    }
}

fn group_of(label: &str) -> char {
    label.chars().next().unwrap_or('?')
}

/// End-to-end schematic of a protein: disorder, cassettes by group, coiled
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
                        group_of(&c.label)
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
    // Charge blocks of significantly patterned disordered regions
    let charge_blocks: Vec<melm::charge::Block> = r
        .charge_patterns
        .iter()
        .filter(|p| p.blocks_q <= CHARGE_Q || p.arrangement_q <= CHARGE_Q)
        .flat_map(|p| p.blocks.iter().copied())
        .collect();
    if !charge_blocks.is_empty() {
        let _ = writeln!(
            out,
            "  {:<10}{}",
            "charge",
            track(&|from, to| {
                charge_blocks
                    .iter()
                    .find(|b| b.start <= to && from <= b.end)
                    .map(|b| if b.sign > 0 { '+' } else { '-' })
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
    let legend = "  disorder ~ disordered, = ordered; ELM cassettes by group letter, r plain repeat (no ELM in phase), # structured repeat; low-complexity tracts by main residue; charge blocks +/-; unit subtypes a/b/c; coils h; clusters * site, - cluster span";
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
    for a in &r.arrays {
        let _ = writeln!(
            out,
            "  Motif array {} {}-{}: {} sites, {}",
            a.class,
            a.start,
            a.end,
            a.sites.len(),
            a.kind()
        );
    }

    // Groups: members, similarity, and how they're arranged
    let labelled: Vec<&CassetteReport> = r
        .cassettes
        .iter()
        .filter(|c| c.analysed && !c.label.is_empty())
        .collect();
    let mut order: Vec<char> = Vec::new();
    for c in &labelled {
        let f = group_of(&c.label);
        if !order.contains(&f) {
            order.push(f);
        }
    }
    for f in &order {
        let members: Vec<usize> = (0..r.cassettes.len())
            .filter(|&i| !r.cassettes[i].label.is_empty() && group_of(&r.cassettes[i].label) == *f)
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
            "  Group {f}: {}; period {}{}",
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
    let sequence: Vec<char> = labelled.iter().map(|c| group_of(&c.label)).collect();
    if sequence.len() >= 2 {
        let text: String = sequence
            .iter()
            .map(|c| c.to_string())
            .collect::<Vec<_>>()
            .join(" ");
        // Interleaved: a group recurs after another group's cassette
        let interleaved = (0..sequence.len()).any(|i| {
            (i + 1..sequence.len()).any(|j| {
                sequence[j] == sequence[i] && sequence[i + 1..j].iter().any(|&x| x != sequence[i])
            })
        });
        let kind = if order.len() == 1 {
            "one group, repeated in separate blocks"
        } else if interleaved {
            "interleaved groups"
        } else {
            "distinct groups in sequence"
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

fn render(r: &ProteinReport, motif_stats: bool) -> String {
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
            "Plain repeat {} {}-{}: period {}, {} units{}, gapped alignment z {:.1}, {:.0}% predicted disordered; no ELM class in phase with the unit",
            c.label, c.start, c.end, c.period, units, consensus, c.gapped_z, c.disorder * 100.0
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
    if !r.cassettes.is_empty()
        || !r.coiled_coils.is_empty()
        || !r.tracts.is_empty()
        || !r.arrays.is_empty()
        || r.charge_patterns
            .iter()
            .any(|p| p.blocks_q <= CHARGE_Q || p.arrangement_q <= CHARGE_Q)
    {
        out += &architecture(r);
    }
    for c in &active {
        let a = c.alignment.as_ref().unwrap();
        let _ = writeln!(
            out,
            "\n--- Cassette {} [{}] {}-{}: {}, period {} (periodogram z {:.1}; gapped alignment z {:.1}, {}), {} units, {:.0}% predicted disordered, complexity {:.2}, heptad score {:.2}",
            c.id, c.label, c.start, c.end, c.kind.label(), c.period, c.max_z, c.gapped_z, sig_text(&c.repeat), a.units.len(), c.disorder * 100.0, c.complexity, c.heptad
        );
        if let Some(k) = &c.composite {
            let _ = writeln!(
                out,
                "Composite unit: {} sub-units of period {}, subtypes {} ({}){}",
                k.parts,
                k.sub_period,
                short(&k.pattern),
                sig_text(&k.sig),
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
                "Unit subtypes: {} types, {} (silhouette {:.2}{}){}",
                t.types,
                short(&t.pattern),
                t.silhouette,
                if c.composite.as_ref().is_some_and(|k| k.grown) {
                    String::new()
                } else {
                    format!(", {}", sig_text(&c.types_sig))
                },
                if !c.types_sig.called(FDR) {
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
            // Motifs against the consensus unit: repeats are made by copying
            // a unit, so a motif in the consensus is inherited by every copy;
            // copies that lost it, and sites gained in some copies, are the
            // informative part
            let n = a.units.len();
            let _ = writeln!(
                out,
                "{:<26} {:<19} {:>6} {:>7} {:>16} {:>6} {:>5} {:>5}  against the consensus unit",
                "class", "kind", "copies", "expect", "phase", "in", "conc", "cols"
            );
            // Copy numbers (1-based); a long list is summarised
            let copies = |list: &[usize]| -> String {
                let shown: Vec<String> = list.iter().take(8).map(|u| (u + 1).to_string()).collect();
                if list.len() > 8 {
                    format!("{} of {n} ({}, ...)", list.len(), shown.join(","))
                } else {
                    shown.join(",")
                }
            };
            for (m, expected) in &c.motifs {
                let h = &m.history;
                let story = match m.kind {
                    MotifKind::Throughout => format!(
                        "sites start at {:.0}% of the unit's columns: the composition makes it common",
                        h.columns_used * 100.0
                    ),
                    _ if !h.consensus_columns.is_empty() && !h.carried.is_empty() => {
                        let mut t = format!(
                            "in the consensus (column {})",
                            h.consensus_columns.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(",")
                        );
                        if h.lost.is_empty() {
                            t += ", kept by every complete copy";
                        } else {
                            t += &format!(", lost from copies {}", copies(&h.lost));
                        }
                        if !h.gains.is_empty() {
                            t += &match h.gains.len() { 1 => "; also gained once elsewhere".to_string(), k => format!("; also gained {k} times elsewhere") };
                        }
                        t
                    }
                    _ => {
                        let mut gained: Vec<usize> = h.gains.iter().map(|g| g.unit).collect();
                        gained.sort_unstable();
                        gained.dedup();
                        format!("not in the consensus; gained in copies {}", copies(&gained))
                    }
                };
                let _ = writeln!(
                    out,
                    "{:<26} {:<19} {:>3}/{:<2} {:>7.2} {:>16} {:>3}/{:<2} {:>5.2} {:>5.2}  {}",
                    m.class,
                    m.kind.label(),
                    m.units_with,
                    n,
                    expected,
                    m.phase.describe(),
                    m.phase.units_in,
                    n,
                    h.concentration,
                    h.columns_used,
                    story
                );
                if m.kind != MotifKind::Throughout {
                    for g in &h.gains {
                        let _ = writeln!(
                            out,
                            "{:>28}gained in copy {}/{} at {}-{} (column {}): {}, {} of {} residues changed from the consensus (copies differ from it at {:.0}% of residues); melm probability {:.1e}, expected {:.2} times in this protein",
                            "",
                            g.unit + 1,
                            n,
                            g.start,
                            g.end,
                            g.column,
                            g.peptide,
                            g.changes,
                            g.length,
                            h.divergence * 100.0,
                            g.probability,
                            g.expected_in_protein
                        );
                    }
                }
            }
            if motif_stats {
                let _ = writeln!(
                    out,
                    "Phase statistics (--motif-stats): chance that this many copies have a site in one window, given how often the class matches by chance. In a repeat made by copying a unit, a motif in the unit is in phase by inheritance, so small p-values mostly restate that the sequence repeats: they are not evidence of function."
                );
                for (m, _) in &c.motifs {
                    if let Some(p) = c.placements.iter().find(|p| p.0.class == m.class) {
                        let _ = writeln!(out, "  {:<26} {}", m.class, sig_text(&p.2));
                    }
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
            "\n--- Motif clusters (block shuffles; called at FDR {FDR} over the run; mostly disordered)"
        );
        for cl in &r.clusters {
            let c = &cl.cluster;
            let _ = writeln!(
                out,
                "{:<26} {:>5}-{:<5} {:>2} sites (expected {:.2}) score {:>5.1} {}  spacing {:.1}±{:.1}{}  {}",
                cl.class,
                c.start,
                c.end,
                c.sites,
                c.expected,
                c.score,
                sig_text(&cl.sig),
                c.mean_spacing,
                c.spacing_sd,
                cl.spacing_periods.map_or(String::new(), |s| format!(" ({s:.2} periods)")),
                cl.relation
            );
        }
    }
    if !r.arrays.is_empty() {
        let _ = writeln!(
            out,
            "\n--- Motif-anchored arrays (ELM sites at varying spacing; the sequence between them is not a repeat)"
        );
        for a in &r.arrays {
            let _ = writeln!(
                out,
                "{:<26} {:>5}-{:<5} {:>2} sites, {}; {:.0}% of sites in repeats",
                a.class,
                a.start,
                a.end,
                a.sites.len(),
                a.spacing,
                a.in_repeats * 100.0
            );
            let _ = writeln!(
                out,
                "{:<26} {}: flanking sequence shared {:.2} bits ({}), structural context spread {:.2} vs {:.2} at random positions ({})",
                "",
                a.kind(),
                a.flank_information,
                sig_text(&a.flank),
                a.structure_dispersion,
                a.structure_null,
                sig_text(&a.structure)
            );
            let _ = writeln!(out, "{:<26} flanks: {}", "", a.flank_logo);
            if !a.same_sites.is_empty() {
                let _ = writeln!(out, "{:<26} same sites as {}", "", a.same_sites.join(", "));
            }
            if !a.divergent.is_empty() && a.flank.called(FDR) {
                let list: Vec<String> = a.divergent.iter().map(|d| d.to_string()).collect();
                let _ = writeln!(out, "{:<26} divergent flanks at {}", "", list.join(", "));
            }
        }
    }
    let patterned: Vec<&melm::charge::ChargePattern> = r
        .charge_patterns
        .iter()
        .filter(|p| p.blocks_q <= CHARGE_Q || p.arrangement_q <= CHARGE_Q)
        .collect();
    if !patterned.is_empty() || !r.charge_repeats.is_empty() {
        let _ = writeln!(
            out,
            "\n--- Charge patterning (charge alphabet: + K/R, - D/E; against scrambles of each disordered region; called at FDR {CHARGE_Q}; E-values over the search space)"
        );
        for p in &patterned {
            let mut what = Vec::new();
            if p.blocks_q <= CHARGE_Q {
                what.push("charges clustered into blocks");
            }
            if p.arrangement_q <= CHARGE_Q {
                what.push("acidic and basic blocks arranged non-randomly");
            }
            let _ = writeln!(
                out,
                "disordered {:>5}-{:<5} {}: {} blocks ({:.1} in scrambles; p {:.1e}, E {}, q {:.3}), {} sign changes; signs shuffled among charged positions: blocks p {:.1e}, sign changes p {:.1e} (E {}, q {:.3}); FCR {:.2}, NCPR {:+.2}{}",
                p.start, p.end, what.join("; "), p.blocks.len(), p.blocks_null, p.blocks_p, evalue(p.blocks_e), p.blocks_q, p.alternations, p.sign_blocks_p, p.sign_alternation_p, evalue(p.arrangement_e), p.arrangement_q, p.fcr, p.ncpr,
                if p.extrapolated { format!("; p extrapolated past {} scrambles", p.scrambles.0.max(p.scrambles.1)) } else { String::new() }
            );
            let text = p.block_string();
            let shown: String = text.chars().take(160).collect();
            let _ = writeln!(
                out,
                "{:<24}blocks: {}{}",
                "",
                shown,
                if text.len() > 160 { " ..." } else { "" }
            );
        }
        for (c, sequence_repeat) in &r.charge_repeats {
            let _ = writeln!(
                out,
                "charge-periodic {:>5}-{:<5} period {} (z {:.1}): {}",
                c.start,
                c.end,
                c.period,
                c.max_z,
                if *sequence_repeat {
                    "the sequence repeats too (cassette or tract)"
                } else {
                    "the charge pattern repeats, the sequence does not"
                }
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
    let mut charge = std::fs::File::create(format!("{dir}/charge_patterns.tsv"))?;
    let mut gains = std::fs::File::create(format!("{dir}/cassette_gains.tsv"))?;
    writeln!(
        gains,
        "cassette\tclass\tkind\tcopy\tcopies\tstart\tend\tcolumn\tpeptide\tchanged\tlength\tcopy_divergence\tmelm_probability\texpected_in_protein"
    )?;
    writeln!(
        charge,
        "protein\tname\tstart\tend\tfcr\tncpr\tblocks\tblocks_in_scrambles\tsign_changes\tblocks_p\tblocks_e\tblocks_q\tsign_blocks_p\tsign_changes_p\tarrangement_p\tarrangement_e\tarrangement_q\tscrambles_full\tscrambles_signs\textrapolated\tblock_layout"
    )?;
    writeln!(
        coiled,
        "protein\tstart\tend\theptad_score\tdisorder\tcomplexity\tmod_sites\toverlapping_clusters"
    )?;
    writeln!(cassettes, "cassette\tprotein\tstart\tend\tperiod\tmax_z\tunits\tdisorder\tcomplexity\theptad\tkind\tclass\tperiodic_motifs")?;
    writeln!(motifs, "cassette\tclass\tkind\tsites\tunits_with\tunits\texpected\tphase_r\tphase_p\tphase_e\tphase_q\tphase_window\tphase_exact\tphase_spread\tunits_in_phase\tconcentration\tcolumns_used\tconsensus_columns\tcopies_carrying\tcopies_lost\tgains\tper_unit\tcolumn\tmodulo_r\tmodulo_p\tmean_spacing\tspacing_periods\trelative_conservation\tsite_starts")?;
    writeln!(clusters, "protein\tclass\tstart\tend\tsites\texpected\tscore\tp_block\tdisorder\tmean_spacing\tspacing_sd\tspacing_cv\tcassette\tspacing_periods\trelation\tsite_starts")?;
    writeln!(
        coclusters,
        "protein\tclass_a\tclass_b\tsites_a\tsites_overlapping\tshared_residue_fraction\tkind"
    )?;
    for r in reports {
        for p in &r.charge_patterns {
            writeln!(
                charge,
                "{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{:.2}\t{}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{}\t{}\t{}\t{}",
                r.accession,
                r.name,
                p.start,
                p.end,
                p.fcr,
                p.ncpr,
                p.blocks.len(),
                p.blocks_null,
                p.alternations,
                p.blocks_p,
                p.blocks_e,
                p.blocks_q,
                p.sign_blocks_p,
                p.sign_alternation_p,
                p.arrangement_p(),
                p.arrangement_e,
                p.arrangement_q,
                p.scrambles.0,
                p.scrambles.1,
                p.extrapolated,
                p.block_string()
            )?;
        }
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
            for (m, _) in c
                .motifs
                .iter()
                .filter(|m| m.0.kind != MotifKind::Throughout)
            {
                for g in &m.history.gains {
                    writeln!(
                        gains,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3e}\t{:.3e}",
                        c.id,
                        m.class,
                        m.kind.label(),
                        g.unit + 1,
                        units,
                        g.start,
                        g.end,
                        g.column,
                        g.peptide,
                        g.changes,
                        g.length,
                        m.history.divergence,
                        g.probability,
                        g.expected_in_protein
                    )?;
                }
            }
            for (m, e) in &c.motifs {
                let starts: Vec<String> = m.sites.iter().map(|s| s.to_string()).collect();
                let sig = c
                    .placements
                    .iter()
                    .find(|p| p.0.class == m.class)
                    .map_or(Sig::default(), |p| p.2);
                writeln!(
                    motifs,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3}\t{:.3e}\t{:.3e}\t{:.3e}\t{}\t{}\t{:.2}\t{}\t{:.3}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3e}\t{:.2}\t{:.3}\t{:.3}\t{}",
                    c.id, m.class, m.kind.label(), m.sites.len(), m.units_with, units, e, m.phase_r, m.phase_p, sig.e, sig.q,
                    m.phase.width, m.phase.exact, m.phase.spread, m.phase.units_in,
                    m.history.concentration, m.history.columns_used,
                    m.history.consensus_columns.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(","),
                    m.history.carried.len(),
                    m.history.lost.iter().map(|u| (u + 1).to_string()).collect::<Vec<_>>().join(","),
                    m.history.gains.len(),
                    m.per_unit, m.phase.centre,
                    m.modulo_r, m.modulo_p, m.mean_spacing, m.spacing_periods, m.relative_conservation, starts.join(",")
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
                serde_json::json!({"sub_period": k.sub_period, "parts": k.parts, "pattern": k.pattern, "p": k.sig.p, "e": k.sig.e, "q": k.sig.q, "grown": k.grown})
            });
            let mixed = c
                .mixed()
                .map(|t| serde_json::json!({"types": t.types, "pattern": t.pattern, "p": t.p, "arrangement": arrangement(&t.pattern)}));
            serde_json::json!({
                "id": c.id, "label": c.label, "class": c.class(),
                "group": if c.label.is_empty() || c.plain() { None } else { Some(group_of(&c.label).to_string()) },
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
        "arrays": r.arrays.iter().map(|a| serde_json::json!({
            "class": a.class, "start": a.start, "end": a.end, "kind": a.kind(),
            "sites": a.sites.iter().map(|s| [s.start, s.end]).collect::<Vec<_>>(), "gaps": a.gaps,
            "spacing": a.spacing, "flank_information": a.flank_information, "flank_p": a.flank.p, "flank_e": a.flank.e, "flank_q": a.flank.q,
            "flank_logo": a.flank_logo, "divergent": a.divergent, "in_repeats": a.in_repeats, "same_sites": a.same_sites,
            "structure_dispersion": a.structure_dispersion, "structure_null": a.structure_null, "structure_p": a.structure.p, "structure_e": a.structure.e, "structure_q": a.structure.q,
        })).collect::<Vec<_>>(),
        "charge_patterns": r.charge_patterns.iter().map(|p| serde_json::json!({
            "start": p.start, "end": p.end, "fcr": p.fcr, "ncpr": p.ncpr,
            "blocks": p.blocks.iter().map(|b| serde_json::json!({"sign": b.sign, "start": b.start, "end": b.end})).collect::<Vec<_>>(),
            "blocks_p": p.blocks_p, "blocks_null": p.blocks_null, "alternations": p.alternations,
            "sign_blocks_p": p.sign_blocks_p, "sign_alternation_p": p.sign_alternation_p,
            "blocks_q": p.blocks_q, "arrangement_q": p.arrangement_q,
            "blocks_e": p.blocks_e, "arrangement_e": p.arrangement_e, "arrangement_p": p.arrangement_p(),
            "scrambles": [p.scrambles.0, p.scrambles.1], "extrapolated": p.extrapolated,
        })).collect::<Vec<_>>(),
        "charge_repeats": r.charge_repeats.iter().map(|(c, seq_rep)| serde_json::json!({
            "start": c.start, "end": c.end, "period": c.period, "z": c.max_z, "sequence_repeats": seq_rep,
        })).collect::<Vec<_>>(),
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
        if !r.cassettes.is_empty()
            || !r.coiled_coils.is_empty()
            || !r.tracts.is_empty()
            || !r.arrays.is_empty()
            || !r.charge_patterns.is_empty()
        {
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
                .map(|(m, e)| serde_json::json!({"class": m.class, "kind": m.kind.label(), "spans": m.spans, "units_with": m.units_with, "phase_p": m.phase_p,
                    "phase": {"window": m.phase.width, "centre": m.phase.centre, "exact": m.phase.exact, "spread": m.phase.spread, "units_in": m.phase.units_in},
                    "history": {"consensus_columns": m.history.consensus_columns, "carried": m.history.carried, "lost": m.history.lost,
                        "concentration": m.history.concentration, "columns_used": m.history.columns_used, "divergence": m.history.divergence,
                        "gains": m.history.gains.iter().map(|g| serde_json::json!({"copy": g.unit + 1, "start": g.start, "end": g.end, "column": g.column,
                            "peptide": g.peptide, "changed": g.changes, "length": g.length, "melm_probability": g.probability, "expected_in_protein": g.expected_in_protein})).collect::<Vec<_>>()}, "expected": e}))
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
