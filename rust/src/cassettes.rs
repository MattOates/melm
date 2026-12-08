//! Cassettes: repeat regions cut into units and aligned, so ELM matches can
//! be placed within the repeat unit.
//!
//! - **Wraparound alignment** (Fischetti et al. 1993, as used by RADAR):
//!   the region is aligned with gaps against a circular profile of the
//!   repeat's period; every time the alignment wraps from the last column
//!   back to the first, a new unit starts, so units can vary in length. The
//!   profile starts as the region folded at the period and is refined from
//!   each alignment. It is then rotated so units break at the most variable
//!   column, keeping the conserved core of the unit together.
//! - **Motifs in the unit**: where each ELM class's sites fall (unit and
//!   column), how many units carry them (occupancy), whether they sit at a
//!   consistent position (phase coherence, a Rayleigh test on positions as
//!   angles, from the alignment and from plain position modulo the period),
//!   their spacing relative to the period, and whether they sit in conserved
//!   or variable columns.
//! - **Coiled-coil heptads**: hydrophobic a and d positions, with the heptad
//!   position of any site reported.

use crate::repeats::Matrix;
use crate::stats::{global_composition, permutation_p, Rng, ALPHABET};
use std::f64::consts::PI;

fn index(residue: u8) -> Option<usize> {
    ALPHABET
        .iter()
        .position(|&a| a == residue.to_ascii_uppercase())
}

#[derive(Debug, Clone)]
pub struct AlignSettings {
    pub gap_open: f64,
    pub gap_extend: f64,
    pub iterations: usize,
    /// Pseudocounts (of the global background) added to each profile column
    pub pseudocount: f64,
}

impl Default for AlignSettings {
    fn default() -> AlignSettings {
        AlignSettings {
            gap_open: 8.0,
            gap_extend: 1.0,
            iterations: 4,
            pseudocount: 1.0,
        }
    }
}

/// Where a residue of the region went: its unit, and the profile column it
/// matched (or, if `inserted`, the column it was inserted after)
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    pub unit: usize,
    pub column: usize,
    pub inserted: bool,
}

/// One repeat unit, 1-based inclusive protein coordinates
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unit {
    pub start: usize,
    pub end: usize,
}

#[derive(Debug, Clone)]
pub struct Column {
    pub consensus: u8,
    /// Fraction of units with a residue in this column
    pub occupancy: f64,
    /// Relative entropy (bits) of the column against the global background
    pub information: f64,
    /// Mean residues inserted after this column per unit
    pub insertions: f64,
}

#[derive(Debug, Clone)]
pub struct Alignment {
    pub period: usize,
    /// 1-based protein position of the region's first residue
    pub offset: usize,
    pub places: Vec<Place>,
    pub units: Vec<Unit>,
    pub columns: Vec<Column>,
    /// Residue frequencies per column of the unit (ALPHABET order)
    pub profile: Vec<[f64; 20]>,
    pub score: f64,
}

impl Alignment {
    /// Placement of a 1-based protein position, if it is in the region
    pub fn place(&self, position: usize) -> Option<Place> {
        position
            .checked_sub(self.offset)
            .and_then(|i| self.places.get(i))
            .copied()
    }

    /// Units with a residue in at least 70% of the columns
    pub fn full_units(&self) -> usize {
        let mut filled = vec![0usize; self.units.len()];
        for pl in self.places.iter().filter(|pl| !pl.inserted) {
            filled[pl.unit] += 1;
        }
        filled
            .iter()
            .filter(|&&f| f as f64 >= 0.7 * self.period as f64)
            .count()
    }

    pub fn mean_information(&self) -> f64 {
        self.columns
            .iter()
            .map(|c| c.information * c.occupancy)
            .sum::<f64>()
            / self.columns.len().max(1) as f64
    }
}

type Profile = Vec<[f64; 20]>;

/// Column scores: the expected substitution score of residue a against
/// each column's distribution
fn column_scores(profile: &Profile, matrix: &Matrix) -> Vec<[f64; 20]> {
    profile
        .iter()
        .map(|f| std::array::from_fn(|a| (0..20).map(|b| f[b] * matrix.score(a, b)).sum()))
        .collect()
}

const FROM_START: u8 = 0;
const FROM_M: u8 = 1;
const FROM_I: u8 = 2;
const FROM_D: u8 = 3;

/// One wraparound alignment of `residues` against `profile`
fn wraparound(
    residues: &[u8],
    profile: &Profile,
    matrix: &Matrix,
    s: &AlignSettings,
) -> (Vec<(usize, bool, bool)>, f64) {
    let (n, p) = (residues.len(), profile.len());
    let scores = column_scores(profile, matrix);
    let ninf = f64::NEG_INFINITY;
    let (mut m, mut ins, mut del) = (vec![ninf; n * p], vec![ninf; n * p], vec![ninf; n * p]);
    let (mut tm, mut ti, mut td) = (vec![0u8; n * p], vec![0u8; n * p], vec![0u8; n * p]);
    let at = |i: usize, c: usize| i * p + c;
    let prev = |c: usize| (c + p - 1) % p;
    for i in 0..n {
        let r = index(residues[i]);
        for c in 0..p {
            let sub = r.map_or(0.0, |a| scores[c][a]);
            if i == 0 {
                m[at(i, c)] = sub;
                tm[at(i, c)] = FROM_START;
                ins[at(i, c)] = -s.gap_open;
                ti[at(i, c)] = FROM_START;
            } else {
                let pc = prev(c);
                let options = [
                    (m[at(i - 1, pc)], FROM_M),
                    (ins[at(i - 1, pc)], FROM_I),
                    (del[at(i - 1, pc)], FROM_D),
                ];
                let (best, from) =
                    options
                        .iter()
                        .fold((ninf, FROM_M), |b, o| if o.0 > b.0 { *o } else { b });
                m[at(i, c)] = best + sub;
                tm[at(i, c)] = from;
                let (open, extend) = (
                    m[at(i - 1, c)] - s.gap_open,
                    ins[at(i - 1, c)] - s.gap_extend,
                );
                ins[at(i, c)] = open.max(extend);
                ti[at(i, c)] = if open >= extend { FROM_M } else { FROM_I };
            }
        }
        // Deletions within a row go round the circle: two passes suffice
        for c in 0..p {
            del[at(i, c)] = m[at(i, prev(c))] - s.gap_open;
            td[at(i, c)] = FROM_M;
        }
        for _ in 0..2 {
            for c in 0..p {
                let extend = del[at(i, prev(c))] - s.gap_extend;
                if extend > del[at(i, c)] {
                    del[at(i, c)] = extend;
                    td[at(i, c)] = FROM_D;
                }
            }
        }
    }
    // Best end in M or I on the last row
    let (mut state, mut c, mut best) = (FROM_M, 0, ninf);
    for col in 0..p {
        if m[at(n - 1, col)] > best {
            (state, c, best) = (FROM_M, col, m[at(n - 1, col)]);
        }
        if ins[at(n - 1, col)] > best {
            (state, c, best) = (FROM_I, col, ins[at(n - 1, col)]);
        }
    }
    // Trace back: for each residue, (column, inserted, starts a new unit)
    let mut path = vec![(0usize, false, false); n];
    let mut i = n - 1;
    let mut wrapped_next = false; // a wrap was crossed after residue i (seen going backwards)
    loop {
        match state {
            FROM_M => {
                path[i] = (c, false, false);
                let from = tm[at(i, c)];
                if from == FROM_START || i == 0 {
                    break;
                }
                if c == 0 {
                    path[i].2 = true; // entered column 0 from column p-1: new unit
                }
                i -= 1;
                c = prev(c);
                state = from;
            }
            FROM_I => {
                path[i] = (c, true, false);
                let from = ti[at(i, c)];
                if from == FROM_START || i == 0 {
                    break;
                }
                i -= 1;
                state = from;
            }
            _ => {
                // Deletion of column c after residue i: moving back a column
                let from = td[at(i, c)];
                if c == 0 {
                    wrapped_next = true;
                }
                c = prev(c);
                state = from;
                if state == FROM_M && wrapped_next {
                    // The wrap happened inside a deletion run: the next
                    // matched residue (i+1) starts a unit
                    if i + 1 < n {
                        path[i + 1].2 = true;
                    }
                    wrapped_next = false;
                }
            }
        }
    }
    (path, best)
}

fn profile_from(
    residues: &[u8],
    path: &[(usize, bool, bool)],
    period: usize,
    pseudocount: f64,
) -> Profile {
    let bg = global_composition();
    let mut counts = vec![[0.0; 20]; period];
    for (r, &(c, inserted, _)) in residues.iter().zip(path) {
        if let (false, Some(a)) = (inserted, index(*r)) {
            counts[c][a] += 1.0;
        }
    }
    counts
        .into_iter()
        .map(|col| {
            let total: f64 = col.iter().sum::<f64>() + pseudocount;
            std::array::from_fn(|a| (col[a] + pseudocount * bg[a]) / total)
        })
        .collect()
}

/// Cut `residues` (the region starting at 1-based protein position
/// `offset`) into units of about `period` and align them
pub fn align(
    residues: &[u8],
    offset: usize,
    period: usize,
    matrix: &Matrix,
    settings: &AlignSettings,
) -> Option<Alignment> {
    if period < 2 || 2 * residues.len() < 3 * period {
        return None;
    }
    // Start from the region folded at the period, then refine
    let mut path: Vec<(usize, bool, bool)> = (0..residues.len())
        .map(|i| (i % period, false, i > 0 && i % period == 0))
        .collect();
    for _ in 0..settings.iterations {
        let profile = profile_from(residues, &path, period, settings.pseudocount);
        path = wraparound(residues, &profile, matrix, settings).0;
    }
    // Rotate so units break after the most variable column, then realign
    let stats = column_stats(residues, &path, period);
    let break_after = (0..period)
        .min_by(|&a, &b| {
            let v =
                |c: usize| stats.0[c].information * stats.0[c].occupancy - stats.0[c].insertions;
            v(a).partial_cmp(&v(b)).unwrap()
        })
        .unwrap();
    let shift = (break_after + 1) % period;
    let rotated: Vec<(usize, bool, bool)> = path
        .iter()
        .map(|&(c, ins, _)| ((c + period - shift) % period, ins, false))
        .collect();
    let profile = profile_from(residues, &rotated, period, settings.pseudocount);
    let (path, score) = wraparound(residues, &profile, matrix, settings);

    // Units from the wraps
    let mut places = Vec::with_capacity(residues.len());
    let mut unit = 0;
    for (k, &(column, inserted, new_unit)) in path.iter().enumerate() {
        if new_unit && k > 0 {
            unit += 1;
        }
        places.push(Place {
            unit,
            column,
            inserted,
        });
    }
    let mut units = vec![
        Unit {
            start: usize::MAX,
            end: 0
        };
        unit + 1
    ];
    for (k, pl) in places.iter().enumerate() {
        let pos = offset + k;
        units[pl.unit].start = units[pl.unit].start.min(pos);
        units[pl.unit].end = units[pl.unit].end.max(pos);
    }
    let (columns, _) = column_stats(residues, &path, period);
    let mut aligned = Alignment {
        period,
        offset,
        places,
        units,
        columns,
        profile,
        score,
    };
    // Occupancy and insertions are per unit
    let n_units = aligned.units.len() as f64;
    let mut matched = vec![0.0; period];
    let mut inserted = vec![0.0; period];
    for pl in &aligned.places {
        if pl.inserted {
            inserted[pl.column] += 1.0;
        } else {
            matched[pl.column] += 1.0;
        }
    }
    for (c, col) in aligned.columns.iter_mut().enumerate() {
        col.occupancy = (matched[c] / n_units).min(1.0);
        col.insertions = inserted[c] / n_units;
    }
    Some(aligned)
}

/// Per-column consensus and information (and a count of units seen)
fn column_stats(
    residues: &[u8],
    path: &[(usize, bool, bool)],
    period: usize,
) -> (Vec<Column>, usize) {
    let bg = global_composition();
    let mut counts = vec![[0.0f64; 20]; period];
    let mut inserted = vec![0.0; period];
    let units = 1 + path.iter().skip(1).filter(|p| p.2).count();
    for (r, &(c, ins, _)) in residues.iter().zip(path) {
        if ins {
            inserted[c] += 1.0;
        } else if let Some(a) = index(*r) {
            counts[c][a] += 1.0;
        }
    }
    let columns = (0..period)
        .map(|c| {
            let total: f64 = counts[c].iter().sum();
            let consensus = (0..20)
                .max_by(|&a, &b| counts[c][a].partial_cmp(&counts[c][b]).unwrap())
                .map_or(b'X', |a| ALPHABET[a]);
            let information = if total == 0.0 {
                0.0
            } else {
                (0..20)
                    .filter(|&a| counts[c][a] > 0.0)
                    .map(|a| {
                        let f = counts[c][a] / total;
                        f * (f / bg[a]).log2()
                    })
                    .sum()
            };
            Column {
                consensus,
                occupancy: total / units as f64,
                information,
                insertions: inserted[c] / units as f64,
            }
        })
        .collect();
    (columns, units)
}

/// Mean resultant length and Rayleigh test p-value (Zar's approximation)
/// for angles in radians
pub fn rayleigh(angles: &[f64]) -> (f64, f64) {
    let n = angles.len() as f64;
    if n < 2.0 {
        return (f64::NAN, 1.0);
    }
    let (c, s) = angles
        .iter()
        .fold((0.0, 0.0), |(c, s), a| (c + a.cos(), s + a.sin()));
    let r = (c * c + s * s).sqrt();
    let p = ((1.0 + 4.0 * n + 4.0 * (n * n - r * r)).sqrt() - (1.0 + 2.0 * n)).exp();
    (r / n, p.clamp(0.0, 1.0))
}

/// How one ELM class sits in a cassette
#[derive(Debug, Clone)]
pub struct MotifInCassette {
    pub class: String,
    /// Site starts (1-based) inside the cassette
    pub sites: Vec<usize>,
    /// Site spans (1-based inclusive) inside the cassette
    pub spans: Vec<(usize, usize)>,
    pub units_with: usize,
    pub occupancy: f64,
    /// Mean resultant length and Rayleigh p of site positions in the unit, from the alignment
    pub phase_r: f64,
    pub phase_p: f64,
    /// The same from position modulo the period (no alignment)
    pub modulo_r: f64,
    pub modulo_p: f64,
    /// Column (in the aligned unit) where sites most often start
    pub column: usize,
    /// Sites per unit implied by the phase test: phase coherence is tested
    /// at harmonics 1-3, so a motif twice per unit (at columns c and c+p/2)
    /// is coherent at harmonic 2
    pub per_unit: usize,
    /// Mean spacing between consecutive sites, and as a multiple of the period
    pub mean_spacing: f64,
    pub spacing_periods: f64,
    /// Mean information of the columns the sites cover, relative to the cassette's mean
    pub relative_conservation: f64,
    pub kind: MotifKind,
    /// Units without the motif (for periodic and degenerate ones)
    pub missing_units: Vec<usize>,
    /// Units with a site
    pub units: Vec<usize>,
    /// Units in the cassette
    pub n_units: usize,
    /// The phase window: where in the unit most copies carry a site, and
    /// how tightly
    pub phase: PhaseTest,
    /// Against the repeat's consensus unit: inherited, lost and gained
    pub history: History,
}

/// A motif site in a copy where the consensus unit has none: gained after
/// the copies diverged
#[derive(Debug, Clone, Default)]
pub struct Gain {
    /// Copy (0-based unit index) and site (1-based protein positions)
    pub unit: usize,
    pub start: usize,
    pub end: usize,
    /// Column of the unit where the site starts
    pub column: usize,
    /// Residues of the site that differ from the consensus (or are
    /// insertions relative to it), out of `length`
    pub changes: usize,
    pub length: usize,
    /// The site's residues, melm's probability of them (from amino acid
    /// frequencies) and so how often they'd occur by chance in a protein
    /// this long
    pub peptide: String,
    pub probability: f64,
    pub expected_in_protein: f64,
}

/// A motif against the repeat's consensus unit. Repeats arise by copying a
/// unit, so a motif in the consensus is inherited by every copy: the
/// informative parts are the copies that lost it and the copies that
/// gained a site the consensus lacks.
#[derive(Debug, Clone, Default)]
pub struct History {
    /// Columns of the consensus unit where the class matches
    pub consensus_columns: Vec<usize>,
    /// Copies with a site within two columns of a consensus match
    pub carried: Vec<usize>,
    /// Complete copies without one
    pub lost: Vec<usize>,
    /// Sites away from every consensus match
    pub gains: Vec<Gain>,
    /// Fraction of the unit's columns where some copy has a site starting:
    /// near 1 when the composition makes the motif match anywhere
    pub columns_used: f64,
    /// Fraction of the sites inside the main phase window
    pub concentration: f64,
    /// Fraction of the copies' residues that differ from the consensus
    /// (or are insertions): how far copies have drifted, the background
    /// for judging how many changes a gain needed
    pub divergence: f64,
}

/// Compare a placed motif with the consensus unit. `consensus_columns` are
/// the columns where the class matches the consensus (read circularly);
/// `seq` is the whole protein.
pub fn history(
    m: &MotifInCassette,
    alignment: &Alignment,
    seq: &[u8],
    consensus_columns: &[usize],
) -> History {
    let period = alignment.period.max(1);
    let distance = |a: usize, b: usize| {
        let d = a.abs_diff(b);
        d.min(period - d)
    };
    let near_consensus = |c: usize| consensus_columns.iter().any(|&k| distance(c, k) <= 2);
    let places: Vec<(usize, usize, Place)> = m
        .spans
        .iter()
        .filter_map(|&(s, e)| alignment.place(s).map(|pl| (s, e, pl)))
        .collect();
    let mut carried: Vec<usize> = places
        .iter()
        .filter(|(_, _, pl)| near_consensus(pl.column))
        .map(|(_, _, pl)| pl.unit)
        .collect();
    carried.sort_unstable();
    carried.dedup();
    // Complete copies: residues in at least 70% of the columns
    let mut filled = vec![0usize; alignment.units.len()];
    for pl in alignment.places.iter().filter(|pl| !pl.inserted) {
        filled[pl.unit] += 1;
    }
    let lost: Vec<usize> = if consensus_columns.is_empty() {
        Vec::new()
    } else {
        (0..alignment.units.len())
            .filter(|&u| filled[u] as f64 >= 0.7 * period as f64 && !carried.contains(&u))
            .collect()
    };
    let changes_in = |start: usize, end: usize| -> usize {
        (start..=end)
            .filter(|&pos| match alignment.place(pos) {
                Some(pl) if !pl.inserted => {
                    seq.get(pos - 1).map(|r| r.to_ascii_uppercase())
                        != Some(alignment.columns[pl.column].consensus)
                }
                _ => true,
            })
            .count()
    };
    let gains: Vec<Gain> = places
        .iter()
        .filter(|(_, _, pl)| !near_consensus(pl.column))
        .map(|&(start, end, pl)| {
            let peptide = String::from_utf8_lossy(&seq[start - 1..end.min(seq.len())]).to_string();
            let probability = crate::assign::score(&peptide).0;
            Gain {
                unit: pl.unit,
                start,
                end,
                column: pl.column,
                changes: changes_in(start, end),
                length: end - start + 1,
                expected_in_protein: probability
                    * (seq.len() + 1).saturating_sub(end - start + 1) as f64,
                peptide,
                probability,
            }
        })
        .collect();
    let mut columns: Vec<usize> = places.iter().map(|(_, _, pl)| pl.column).collect();
    columns.sort_unstable();
    columns.dedup();
    let in_window = places
        .iter()
        .filter(|(_, _, pl)| distance(pl.column, m.phase.centre) <= m.phase.width / 2)
        .count();
    let differing = alignment
        .places
        .iter()
        .enumerate()
        .filter(|(k, pl)| {
            pl.inserted
                || seq
                    .get(alignment.offset + k - 1)
                    .map(|r| r.to_ascii_uppercase())
                    != Some(alignment.columns[pl.column].consensus)
        })
        .count();
    History {
        consensus_columns: consensus_columns.to_vec(),
        carried,
        lost,
        gains,
        columns_used: columns.len() as f64 / period as f64,
        concentration: in_window as f64 / places.len().max(1) as f64,
        divergence: differing as f64 / alignment.places.len().max(1) as f64,
    }
}

impl MotifInCassette {
    /// Whether the phase test applies (sites in at least two units)
    pub fn testable(&self) -> bool {
        self.units.len() >= 2
    }

    /// Set the kind from the motif's history against the consensus unit:
    /// inherited (periodic, or degenerate where copies lost it), gained in
    /// a subset of copies at a consistent place (unit variant) or in one or
    /// two (unit-specific), scattered, or throughout the unit
    pub fn classify(&mut self, history: History) {
        let n = self.n_units.max(1);
        self.kind = if history.columns_used >= 0.5 && self.sites.len() >= 3 {
            MotifKind::Throughout
        } else if !history.consensus_columns.is_empty() && !history.carried.is_empty() {
            let carried = history.carried.len() as f64 / n as f64;
            if carried >= 0.5 {
                MotifKind::Periodic
            } else if carried >= 0.2 || history.carried.len() >= 2 {
                MotifKind::Degenerate
            } else {
                MotifKind::UnitSpecific
            }
        } else if self.phase.units_in >= 3 {
            MotifKind::Variant
        } else if self.units.len() <= 2 {
            MotifKind::UnitSpecific
        } else {
            MotifKind::Scattered
        };
        self.missing_units = if matches!(self.kind, MotifKind::Periodic | MotifKind::Degenerate) {
            history.lost.clone()
        } else {
            Vec::new()
        };
        self.history = history;
    }

    /// Set the kind from a phase call made elsewhere (e.g. at a false
    /// discovery rate over a whole run)
    pub fn reclassify(&mut self, coherent: bool) {
        let coherent = coherent && self.testable();
        // Occupancy of the in-phase window: units with a site there
        let in_phase = self.phase.units_in as f64 / self.n_units.max(1) as f64;
        self.kind = kind_of(coherent, in_phase, self.units.len(), self.n_units);
        self.missing_units = if matches!(self.kind, MotifKind::Periodic | MotifKind::Degenerate) {
            (0..self.n_units)
                .filter(|u| !self.units.contains(u))
                .collect()
        } else {
            Vec::new()
        };
    }
}

fn kind_of(coherent: bool, occupancy: f64, units_with: usize, n_units: usize) -> MotifKind {
    if coherent && occupancy >= 0.5 {
        MotifKind::Periodic
    } else if coherent && occupancy >= 0.2 {
        MotifKind::Degenerate
    } else if coherent && units_with >= 3 {
        MotifKind::Variant
    } else if units_with <= 2 && n_units >= 4 {
        MotifKind::UnitSpecific
    } else {
        MotifKind::Scattered
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MotifKind {
    /// In most units, at a consistent position: part of the repeated unit
    Periodic,
    /// At a consistent position but in only some units: eroded copies
    Degenerate,
    /// At a consistent position in a small subset of units: a unit subtype
    /// (such as the lysine-containing distal heptads of the RNA polymerase
    /// II CTD)
    Variant,
    /// In one or two units only: a one-off in the cassette
    UnitSpecific,
    /// Several units, no consistent position
    Scattered,
    /// Matching throughout the unit: the repeat's composition makes the
    /// motif common (a PxxP pattern in a proline-rich run), not a place in
    /// the unit
    Throughout,
}

impl MotifKind {
    pub fn label(self) -> &'static str {
        match self {
            MotifKind::Periodic => "periodic",
            MotifKind::Degenerate => "degenerate",
            MotifKind::Variant => "unit variant",
            MotifKind::UnitSpecific => "unit-specific",
            MotifKind::Scattered => "scattered",
            MotifKind::Throughout => "throughout the unit",
        }
    }
}

/// Place one class's sites (1-based inclusive spans) in the cassette
pub fn motif_in_cassette(
    class: &str,
    spans: &[(usize, usize)],
    alignment: &Alignment,
    expected: f64,
) -> Option<MotifInCassette> {
    let first = alignment.units.first()?.start;
    let last = alignment.units.last()?.end;
    let inside: Vec<(usize, usize)> = spans
        .iter()
        .copied()
        .filter(|&(s, _)| s >= first && s <= last)
        .collect();
    if inside.is_empty() {
        return None;
    }
    let p = alignment.period as f64;
    let places: Vec<Place> = inside
        .iter()
        .filter_map(|&(s, _)| alignment.place(s))
        .collect();
    let angles: Vec<f64> = places
        .iter()
        .map(|pl| 2.0 * PI * (pl.column as f64 + if pl.inserted { 0.5 } else { 0.0 }) / p)
        .collect();
    let modulo: Vec<f64> = inside
        .iter()
        .map(|&(s, _)| 2.0 * PI * ((s - first) % alignment.period) as f64 / p)
        .collect();
    // Test harmonics 1-3 (motifs 1-3 times per unit), Bonferroni corrected
    const HARMONICS: usize = 3;
    let at = |angles: &[f64], k: usize| {
        rayleigh(&angles.iter().map(|a| a * k as f64).collect::<Vec<_>>())
    };
    let per_unit = (1..=HARMONICS)
        .min_by(|&a, &b| at(&angles, a).1.partial_cmp(&at(&angles, b).1).unwrap())
        .unwrap();
    // Rayleigh's mean resultant length (at the best of harmonics 1-3, so
    // two sites per unit show as 2 per unit) describes how tight the phase
    // is; the test itself is the rate-aware window test
    let (phase_r, _) = at(&angles, per_unit);
    let phase = phase_test(&places, alignment.period, alignment.units.len(), expected);
    let phase_p = phase.p;
    let (modulo_r, modulo_p) = at(&modulo, per_unit);
    let modulo_p = (modulo_p * HARMONICS as f64).min(1.0);
    let mut units: Vec<usize> = places.iter().map(|pl| pl.unit).collect();
    units.sort_unstable();
    units.dedup();
    let n_units = alignment.units.len();
    let occupancy = units.len() as f64 / n_units as f64;
    let mut column_counts = vec![0usize; alignment.period];
    places.iter().for_each(|pl| column_counts[pl.column] += 1);
    let column = (0..alignment.period)
        .max_by_key(|&c| column_counts[c])
        .unwrap_or(0);
    let gaps: Vec<f64> = inside
        .windows(2)
        .map(|w| (w[1].0 - w[0].0) as f64)
        .collect();
    let mean_spacing = if gaps.is_empty() {
        f64::NAN
    } else {
        gaps.iter().sum::<f64>() / gaps.len() as f64
    };
    // Conservation of the columns the sites cover
    let mut covered = Vec::new();
    for &(s, e) in &inside {
        for pos in s..=e {
            if let Some(pl) = alignment.place(pos) {
                covered.push(if pl.inserted {
                    0.0
                } else {
                    alignment.columns[pl.column].information
                });
            }
        }
    }
    let mean_cov = covered.iter().sum::<f64>() / covered.len().max(1) as f64;
    let relative_conservation = mean_cov / alignment.mean_information().max(1e-9);
    // Coherent: significant, or (for short cassettes with few sites, where
    // the test has little power) very tightly phased and nominally significant
    // A provisional call; a run applies its own (false discovery rate)
    let coherent = phase.units_in >= 2 && phase_p <= 0.01;
    let kind = kind_of(
        coherent,
        phase.units_in as f64 / n_units as f64,
        units.len(),
        n_units,
    );
    let missing_units = if matches!(kind, MotifKind::Periodic | MotifKind::Degenerate) {
        (0..n_units).filter(|u| !units.contains(u)).collect()
    } else {
        Vec::new()
    };
    Some(MotifInCassette {
        class: class.to_string(),
        sites: inside.iter().map(|s| s.0).collect(),
        spans: inside,
        units_with: units.len(),
        occupancy,
        phase_r,
        phase_p,
        modulo_r,
        modulo_p,
        column,
        per_unit,
        mean_spacing,
        spacing_periods: mean_spacing / p,
        relative_conservation,
        kind,
        missing_units,
        units,
        n_units,
        phase,
        history: History::default(),
    })
}

/// Where a class's sites sit in the unit, allowing some jiggle: the
/// window of the unit (exact column, ±1, ±2, or about 15% of a long unit)
/// in which most copies carry a site (the narrowest such window), and,
/// optionally reported, how surprising that is given how often the class
/// matches by chance. In a duplicated repeat a motif in the unit sits in
/// phase by inheritance, so the p-value mostly restates that the sequence
/// repeats: it is a description, not evidence of function.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhaseTest {
    /// Binomial tail of the best window, Bonferroni over window positions
    /// and widths
    pub p: f64,
    /// Width of the best window in columns (1 = exact) and its centre column
    pub width: usize,
    pub centre: usize,
    /// Units with a site in the window
    pub units_in: usize,
    /// Every in-window site at one column, and the mean distance (columns)
    /// of the in-window sites from the commonest column
    pub exact: bool,
    pub spread: f64,
}

impl PhaseTest {
    /// How tightly the sites are phased, for reports
    pub fn describe(&self) -> String {
        if self.units_in < 2 {
            "-".to_string()
        } else if self.exact {
            "exact".to_string()
        } else {
            format!("±{} (spread {:.1})", self.width / 2, self.spread)
        }
    }
}

/// Upper tail P(X >= k) of Binomial(n, q)
fn binomial_upper(n: usize, k: usize, q: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > n || q <= 0.0 {
        return 0.0;
    }
    if q >= 1.0 {
        return 1.0;
    }
    let ln_choose =
        |n: usize, j: usize| -> f64 { (1..=j).map(|i| ((n - j + i) as f64 / i as f64).ln()).sum() };
    (k..=n)
        .map(|j| (ln_choose(n, j) + j as f64 * q.ln() + (n - j) as f64 * (1.0 - q).ln()).exp())
        .sum::<f64>()
        .min(1.0)
}

/// Test whether a class's sites (placed in the aligned unit) fall in one
/// window of the unit in more units than chance gives. `expected` is the
/// class's expected matches over the whole cassette under the null (the
/// cassette's own composition), so rare motifs need fewer units than
/// common ones. Each unit counts once per window.
pub fn phase_test(places: &[Place], period: usize, n_units: usize, expected: f64) -> PhaseTest {
    let mut widths: Vec<usize> = vec![1, 3, 5];
    let wide = (((period as f64 * 0.15).round() as usize) / 2) * 2 + 1;
    if wide > 5 {
        widths.push(wide);
    }
    widths.retain(|&w| w <= period);
    let none = PhaseTest {
        p: 1.0,
        width: 1,
        centre: 0,
        units_in: 0,
        exact: false,
        spread: 0.0,
    };
    if period == 0 || n_units < 2 || widths.is_empty() {
        return none;
    }
    let per_unit = expected.max(1e-12) / n_units as f64;
    let distance = |a: usize, b: usize| {
        let d = a.abs_diff(b);
        d.min(period - d)
    };
    let mut best = none;
    for &w in &widths {
        let half = w / 2;
        // Chance that a unit has at least one site starting in a window of
        // w columns (out of `period`)
        let q = 1.0 - (-per_unit * w as f64 / period as f64).exp();
        for centre in 0..period {
            let mut units: Vec<usize> = places
                .iter()
                .filter(|pl| distance(pl.column, centre) <= half)
                .map(|pl| pl.unit)
                .collect();
            units.sort_unstable();
            units.dedup();
            if units.len() < 2 {
                continue;
            }
            let p = (binomial_upper(n_units, units.len(), q) * period as f64 * widths.len() as f64)
                .min(1.0);
            // The window covering the most copies, the narrowest of those
            // (so copies that agree exactly read as exact), then lowest p
            let better = units.len() > best.units_in
                || (units.len() == best.units_in
                    && (w < best.width || (w == best.width && p < best.p)));
            if better {
                // The in-window site of each unit nearest the centre
                let mut columns: Vec<usize> = units
                    .iter()
                    .map(|&u| {
                        places
                            .iter()
                            .filter(|pl| pl.unit == u && distance(pl.column, centre) <= half)
                            .min_by_key(|pl| distance(pl.column, centre))
                            .unwrap()
                            .column
                    })
                    .collect();
                columns.sort_unstable();
                let mode = *columns
                    .iter()
                    .max_by_key(|&&c| columns.iter().filter(|&&d| d == c).count())
                    .unwrap();
                best = PhaseTest {
                    p,
                    width: w,
                    centre,
                    units_in: units.len(),
                    exact: columns.iter().all(|&c| c == mode),
                    spread: columns
                        .iter()
                        .map(|&c| distance(c, mode) as f64)
                        .sum::<f64>()
                        / columns.len() as f64,
                };
            }
        }
    }
    best
}

/// Coiled-coil heptad check: for the best register, the hydrophobic
/// fraction at whichever of the a and d positions has less of it, above the
/// region's overall hydrophobic fraction. Returns (score, register);
/// `heptad_position` names positions a-g for that register.
pub fn heptad_score(residues: &[u8]) -> (f64, usize) {
    let hydrophobic = |r: u8| {
        matches!(
            r.to_ascii_uppercase(),
            b'L' | b'I' | b'V' | b'M' | b'F' | b'Y'
        )
    };
    let overall =
        residues.iter().filter(|&&r| hydrophobic(r)).count() as f64 / residues.len().max(1) as f64;
    (0..7)
        .map(|register| {
            let frac = |phase: usize| {
                let picked: Vec<u8> = residues
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| (i + 7 - register) % 7 == phase)
                    .map(|(_, &r)| r)
                    .collect();
                picked.iter().filter(|&&r| hydrophobic(r)).count() as f64
                    / picked.len().max(1) as f64
            };
            // Both a and d must be hydrophobic: take the weaker of the two
            (frac(0).min(frac(3)) - overall, register)
        })
        .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap())
        .unwrap_or((0.0, 0))
}

/// A stretch with coiled-coil-like heptads, 1-based inclusive
#[derive(Debug, Clone, PartialEq)]
pub struct CoiledCoil {
    pub start: usize,
    pub end: usize,
    pub score: f64,
    /// Register for `heptad_position`, relative to `start`
    pub register: usize,
}

/// Heptad score of every window of `window` residues (by start position)
pub fn heptad_windows(sequence: &[u8], window: usize) -> Vec<f64> {
    if sequence.len() < window {
        return Vec::new();
    }
    (0..=sequence.len() - window)
        .map(|i| heptad_score(&sequence[i..i + window]).0)
        .collect()
}

/// Coiled-coil-like segments: residues covered by windows whose heptad
/// score reaches `threshold`, merged, at least `min_length` long
pub fn coiled_coils(
    sequence: &[u8],
    window: usize,
    threshold: f64,
    min_length: usize,
) -> Vec<CoiledCoil> {
    let scores = heptad_windows(sequence, window);
    let mut covered = vec![false; sequence.len()];
    for (i, &s) in scores.iter().enumerate() {
        if s >= threshold {
            covered[i..i + window].iter_mut().for_each(|c| *c = true);
        }
    }
    let mut out = Vec::new();
    let mut i = 0;
    while i < covered.len() {
        if !covered[i] {
            i += 1;
            continue;
        }
        let start = i;
        while i < covered.len() && covered[i] {
            i += 1;
        }
        if i - start >= min_length {
            let (score, register) = heptad_score(&sequence[start..i]);
            out.push(CoiledCoil {
                start: start + 1,
                end: i,
                score,
                register,
            });
        }
    }
    out
}

/// Heptad position (a-g) of offset `i` into a region with `register`
pub fn heptad_position(i: usize, register: usize) -> char {
    b"abcdefg"[(i + 7 - register) % 7] as char
}

/// A text cartoon of the aligned cassette: consensus, conservation,
/// occupancy and insertion hot spots per column, a track for each motif
/// class (how many units have the motif covering each column), and the
/// units themselves laid out by column.
pub fn cartoon(
    alignment: &Alignment,
    sequence: &[u8],
    motifs: &[MotifInCassette],
    max_units: usize,
) -> String {
    let bars = ['·', '▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
    let level = |x: f64, max: f64| bars[((x / max).clamp(0.0, 1.0) * 8.0).round() as usize];
    let p = alignment.period;
    let mut out = String::new();
    let label = |s: &str| format!("{s:>26} ");
    // Ruler
    let ruler: String = (0..p)
        .map(|c| {
            if c % 10 == 0 {
                '|'
            } else if c % 5 == 0 {
                '+'
            } else {
                ' '
            }
        })
        .collect();
    out += &format!("{}{}\n", label("column"), ruler);
    let consensus: String = alignment
        .columns
        .iter()
        .map(|c| {
            if c.information >= 1.0 {
                c.consensus as char
            } else {
                (c.consensus as char).to_ascii_lowercase()
            }
        })
        .collect();
    out += &format!("{}{}\n", label("consensus"), consensus);
    let max_info = alignment
        .columns
        .iter()
        .map(|c| c.information)
        .fold(0.5, f64::max);
    out += &format!(
        "{}{}\n",
        label("agreement (bits)"),
        alignment
            .columns
            .iter()
            .map(|c| level(c.information, max_info))
            .collect::<String>()
    );
    out += &format!(
        "{}{}\n",
        label("occupancy"),
        alignment
            .columns
            .iter()
            .map(|c| level(c.occupancy, 1.0))
            .collect::<String>()
    );
    out += &format!(
        "{}{}\n",
        label("insertions after"),
        alignment
            .columns
            .iter()
            .map(|c| if c.insertions >= 1.0 {
                '^'
            } else if c.insertions >= 0.3 {
                '\''
            } else {
                ' '
            })
            .collect::<String>()
    );
    // Motif tracks: units with the motif covering each column
    let n_units = alignment.units.len() as f64;
    for m in motifs {
        let mut coverage = vec![std::collections::HashSet::new(); p];
        for &(s, e) in &m.spans {
            for pos in s..=e {
                if let Some(pl) = alignment.place(pos) {
                    if !pl.inserted {
                        coverage[pl.column].insert(pl.unit);
                    }
                }
            }
        }
        let track: String = coverage
            .iter()
            .map(|u| {
                if u.is_empty() {
                    ' '
                } else {
                    level(u.len() as f64, n_units)
                }
            })
            .collect();
        let name: String = m.class.chars().take(26).collect();
        let per_unit = if m.per_unit > 1
            && matches!(
                m.kind,
                MotifKind::Periodic | MotifKind::Degenerate | MotifKind::Variant
            ) {
            format!(", {} per unit", m.per_unit)
        } else {
            String::new()
        };
        out += &format!(
            "{}{}  {} {}/{} units{}\n",
            label(&name),
            track,
            m.kind.label(),
            m.units_with,
            alignment.units.len(),
            per_unit
        );
    }
    // Units by column (insertions shown as the count of extra residues)
    out += &format!("{}\n", label("units"));
    for (u, unit) in alignment.units.iter().enumerate().take(max_units) {
        let mut row = vec!['-'; p];
        let mut extra = 0;
        for pos in unit.start..=unit.end {
            let pl = alignment.place(pos).unwrap();
            if pl.inserted {
                extra += 1;
            } else {
                row[pl.column] = sequence[pos - 1] as char;
            }
        }
        let tags: Vec<&str> = motifs
            .iter()
            .filter(|m| {
                m.spans
                    .iter()
                    .any(|&(s, _)| alignment.place(s).is_some_and(|pl| pl.unit == u))
            })
            .map(|m| m.class.as_str())
            .collect();
        out += &format!(
            "{}{}{}{}\n",
            label(&format!("{}-{}", unit.start, unit.end)),
            row.into_iter().collect::<String>(),
            if extra > 0 {
                format!(" +{extra}")
            } else {
                String::new()
            },
            if tags.is_empty() {
                String::new()
            } else {
                format!("  [{}]", tags.join(", "))
            }
        );
    }
    if alignment.units.len() > max_units {
        out += &format!(
            "{}... {} more units\n",
            label(""),
            alignment.units.len() - max_units
        );
    }
    out
}

/// Expected substitution score between residues drawn from two distributions
fn expected_score(f: &[f64; 20], g: &[f64; 20], matrix: &Matrix) -> f64 {
    f.iter()
        .enumerate()
        .map(|(a, fa)| {
            fa * g
                .iter()
                .enumerate()
                .map(|(b, gb)| gb * matrix.score(a, b))
                .sum::<f64>()
        })
        .sum()
}

/// Mean expected score between the columns of `a` and those of `b`, with
/// columns matched in order after rotating `b` by `rotation` (and stretched
/// when the lengths differ)
fn profile_score(a: &[[f64; 20]], b: &[[f64; 20]], rotation: usize, matrix: &Matrix) -> f64 {
    let (la, lb) = (a.len(), b.len());
    (0..la)
        .map(|i| {
            let j = ((i as f64 * lb as f64 / la as f64).round() as usize + rotation) % lb;
            expected_score(&a[i], &b[j], matrix)
        })
        .sum::<f64>()
        / la as f64
}

/// Similarity of two repeat-unit profiles, about 1 for cassettes built from
/// the same unit and 0 for unrelated ones: the mean expected substitution
/// score between matched columns at the best rotation, less the score
/// expected between background residues, scaled by each profile's score
/// against itself
pub fn profile_similarity(a: &[[f64; 20]], b: &[[f64; 20]], matrix: &Matrix) -> f64 {
    if a.is_empty() || b.is_empty() {
        return 0.0;
    }
    let bg = global_composition();
    let mu = expected_score(&bg, &bg, matrix);
    let own_a = profile_score(a, a, 0, matrix) - mu;
    let own_b = profile_score(b, b, 0, matrix) - mu;
    if own_a <= 0.0 || own_b <= 0.0 {
        return 0.0;
    }
    let cross = (0..b.len())
        .map(|r| profile_score(a, b, r, matrix))
        .fold(f64::NEG_INFINITY, f64::max);
    (cross - mu) / (own_a * own_b).sqrt()
}

/// A repeat unit made of 2 or 3 sub-units that alternate between
/// subtypes, e.g. a period-14 unit of two variants of a period-7 unit
#[derive(Debug, Clone)]
pub struct SubUnits {
    pub sub_period: usize,
    /// The subtype test on the region realigned at the sub-period
    pub alternation: SuperUnit,
}

/// Shortest sub-unit a composite may be made of: halves of any unit
/// differ, and with fewer residues the in-register similarity guard is too
/// weak to tell variants of one unit from two unrelated halves
pub const MIN_SUB_UNIT: usize = 6;

/// Realign the region at half and a third of its period, and test whether
/// the shorter units alternate between subtypes in step with the full unit
pub fn sub_units(
    residues: &[u8],
    offset: usize,
    period: usize,
    matrix: &Matrix,
    settings: &AlignSettings,
) -> Option<SubUnits> {
    (2..=3)
        .filter(|&d| period % d == 0 && period / d >= MIN_SUB_UNIT)
        .filter_map(|d| {
            let q = period / d;
            let a = align(residues, offset, q, matrix, settings)?;
            let alternation = unit_subtypes(&a, residues, matrix)?;
            // The sub-units must be variants of one another: neighbours
            // more alike than the composition alone explains
            // Sub-units must be variants of one another: neighbours alike
            // position by position, not just in composition (one EDSSMat62
            // unit per residue better in register than shifted)
            let related = alternation.register_gain >= 1.0;

            (alternation.k == d && related).then_some(SubUnits {
                sub_period: q,
                alternation,
            })
        })
        .min_by(|x, y| x.alternation.p.partial_cmp(&y.alternation.p).unwrap())
}

/// Residue index per unit and column (None where the unit has a gap)
fn unit_grid(alignment: &Alignment, residues: &[u8]) -> Vec<Vec<Option<usize>>> {
    let mut grid = vec![vec![None; alignment.period]; alignment.units.len()];
    for (pl, &r) in alignment.places.iter().zip(residues) {
        if !pl.inserted {
            grid[pl.unit][pl.column] = index(r);
        }
    }
    grid
}

/// Subtypes of the units of one cassette, found by clustering the units
#[derive(Debug, Clone)]
pub struct UnitTypes {
    /// Subtype of each unit, a, b, c in order of first appearance ('.' for
    /// partial units, left out)
    pub pattern: String,
    pub types: usize,
    /// Mean silhouette of the clustering, and the chance of one as good when
    /// residues are shuffled among units within each column
    pub silhouette: f64,
    pub p: f64,
    /// Units per repeat of the pattern, if the subtypes follow a regular
    /// order (abab: 2); None for an irregular mixture
    pub regular: Option<usize>,
    /// Residue frequencies per column for each subtype
    pub profiles: Vec<Vec<[f64; 20]>>,
    /// Shuffles drawn, and whether p was extrapolated past them
    pub draws: usize,
    pub extrapolated: bool,
}

/// k-medoids clustering of units by distance, best of several starts by
/// silhouette
fn cluster_units(d: &[Vec<f64>], k: usize, rng: &mut Rng, starts: usize) -> (Vec<usize>, f64) {
    let n = d.len();
    let mut best = (vec![0; n], 0.0);
    for _ in 0..starts {
        let mut medoids: Vec<usize> = Vec::new();
        while medoids.len() < k {
            let m = rng.below(n);
            if !medoids.contains(&m) {
                medoids.push(m);
            }
        }
        let mut label = vec![0; n];
        for _ in 0..20 {
            for (i, l) in label.iter_mut().enumerate() {
                *l = (0..k)
                    .min_by(|&a, &b| d[i][medoids[a]].partial_cmp(&d[i][medoids[b]]).unwrap())
                    .unwrap();
            }
            let mut changed = false;
            for (g, medoid) in medoids.iter_mut().enumerate() {
                let members: Vec<usize> = (0..n).filter(|&i| label[i] == g).collect();
                if let Some(&m) = members.iter().min_by(|&&a, &&b| {
                    let cost = |x: usize| members.iter().map(|&y| d[x][y]).sum::<f64>();
                    cost(a).partial_cmp(&cost(b)).unwrap()
                }) {
                    changed |= m != *medoid;
                    *medoid = m;
                }
            }
            if !changed {
                break;
            }
        }
        let s = silhouette(d, &label, k);
        if s > best.1 {
            best = (label, s);
        }
    }
    best
}

/// Mean silhouette of a clustering (0 if any group has fewer than 2 units)
fn silhouette(d: &[Vec<f64>], label: &[usize], k: usize) -> f64 {
    let n = d.len();
    let sizes: Vec<usize> = (0..k)
        .map(|g| label.iter().filter(|&&l| l == g).count())
        .collect();
    if sizes.iter().any(|&s| s < 2) {
        return 0.0;
    }
    (0..n)
        .map(|i| {
            let mut sum = vec![0.0; k];
            for j in 0..n {
                if j != i {
                    sum[label[j]] += d[i][j];
                }
            }
            let own = sum[label[i]] / (sizes[label[i]] - 1) as f64;
            let other = (0..k)
                .filter(|&g| g != label[i])
                .map(|g| sum[g] / sizes[g] as f64)
                .fold(f64::INFINITY, f64::min);
            let m = own.max(other);
            if m > 0.0 {
                (other - own) / m
            } else {
                0.0
            }
        })
        .sum::<f64>()
        / n as f64
}

/// Best clustering of units into 2 or 3 subtypes: labels, number of
/// subtypes and silhouette. Units are compared by the fraction of identical
/// residues in the columns both fill.
fn best_unit_clustering(grid: &[Vec<Option<usize>>], rng: &mut Rng) -> (Vec<usize>, usize, f64) {
    let n = grid.len();
    let distance = |x: &[Option<usize>], y: &[Option<usize>]| -> f64 {
        let (mut same, mut m) = (0, 0);
        for (a, b) in x.iter().zip(y) {
            if let (Some(a), Some(b)) = (a, b) {
                same += usize::from(a == b);
                m += 1;
            }
        }
        if m > 0 {
            1.0 - same as f64 / m as f64
        } else {
            1.0
        }
    };
    let d: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| distance(&grid[i], &grid[j])).collect())
        .collect();
    let starts = if n > 100 { 4 } else { 10 };
    (2..=3)
        .filter(|&k| n >= 2 * k)
        .map(|k| {
            let (label, s) = cluster_units(&d, k, rng, starts);
            (label, k, s)
        })
        .max_by(|a, b| a.2.partial_cmp(&b.2).unwrap())
        .unwrap_or((vec![0; n], 1, 0.0))
}

/// Cluster a cassette's units into subtypes. Significance comes from
/// shuffling residues among units within each column, which keeps every
/// column's composition (the profile) but removes subtypes: residues that
/// vary together across columns.
pub fn unit_types(alignment: &Alignment, residues: &[u8]) -> Option<UnitTypes> {
    // Partial units (often at a cassette's ends) are left out: they would
    // otherwise form a "subtype" of their own
    let full = unit_grid(alignment, residues);
    let kept: Vec<usize> = (0..full.len())
        .filter(|&u| {
            full[u].iter().filter(|x| x.is_some()).count() as f64 >= 0.7 * alignment.period as f64
        })
        .collect();
    let grid: Vec<Vec<Option<usize>>> = kept.iter().map(|&u| full[u].clone()).collect();
    let n = grid.len();
    if !(6..=300).contains(&n) {
        return None;
    }
    let mut rng = Rng::new(0xC1A55 + n as u64);
    let (label, k, observed) = best_unit_clustering(&grid, &mut rng);
    if k < 2 || observed <= 0.0 {
        return None;
    }
    // Adaptive: 100 shuffles (20 for long cassettes), tenfold more while
    // extreme, then the tail extrapolated
    let (first, max) = if n > 100 { (20, 200) } else { (100, 1000) };
    let mut shuffled = grid.clone();
    let test = permutation_p(observed, first, max, || {
        for c in 0..alignment.period {
            let mut col: Vec<Option<usize>> = grid.iter().map(|u| u[c]).collect();
            rng.shuffle(&mut col);
            for (u, v) in shuffled.iter_mut().zip(col) {
                u[c] = v;
            }
        }
        best_unit_clustering(&shuffled, &mut rng).2
    });
    let p = test.p;
    // Letters in order of first appearance
    let mut order: Vec<usize> = Vec::new();
    for &l in &label {
        if !order.contains(&l) {
            order.push(l);
        }
    }
    let letters: Vec<usize> = label
        .iter()
        .map(|l| order.iter().position(|o| o == l).unwrap())
        .collect();
    let mut pattern = vec!['.'; full.len()];
    for (&u, &l) in kept.iter().zip(&letters) {
        pattern[u] = (b'a' + l as u8) as char;
    }
    let pattern: String = pattern.into_iter().collect();
    let regular = (2..=3).find(|&m| (0..n).all(|i| letters[i] == letters[i % m]));
    let bg = global_composition();
    let profiles = (0..k)
        .map(|t| {
            (0..alignment.period)
                .map(|c| {
                    let mut f = [0.0; 20];
                    for (u, &l) in grid.iter().zip(&letters) {
                        if let (true, Some(a)) = (l == t, u[c]) {
                            f[a] += 1.0;
                        }
                    }
                    let total = f.iter().sum::<f64>() + 1.0;
                    std::array::from_fn(|a| (f[a] + bg[a]) / total)
                })
                .collect()
        })
        .collect();
    Some(UnitTypes {
        pattern,
        types: k,
        silhouette: observed,
        p,
        regular,
        profiles,
        draws: test.draws,
        extrapolated: test.extrapolated,
    })
}

/// Units that differ in a repeating pattern: unit i is more like unit i+k
/// than its neighbour, as in a cassette of alternating subtypes
#[derive(Debug, Clone)]
pub struct SuperUnit {
    /// Units per super-unit
    pub k: usize,
    /// Mean substitution score between units 1, 2 and 3 apart
    pub scores: Vec<f64>,
    /// Gain of the score at k over neighbours, and its permutation p-value
    pub gain: f64,
    pub p: f64,
    /// Score expected between residues drawn from the cassette's composition
    pub baseline: f64,
    /// Shuffles drawn, and whether p was extrapolated past them
    pub draws: usize,
    pub extrapolated: bool,
    /// How much better neighbouring units score in register (column against
    /// the same column) than shifted against each other: similarity of
    /// position, not just of composition
    pub register_gain: f64,
    /// Subtype of each unit: a, b, ...
    pub pattern: String,
}

/// Test whether a cassette's units alternate between subtypes. Units are
/// compared column by column (residues in shared aligned columns); the
/// score between units k apart is compared with that between neighbours,
/// and the gain is tested against shuffles of the unit order.
pub fn unit_subtypes(alignment: &Alignment, residues: &[u8], matrix: &Matrix) -> Option<SuperUnit> {
    let n = alignment.units.len();
    if n < 6 {
        return None;
    }
    let grid = unit_grid(alignment, residues);
    let pair = |x: &[Option<usize>], y: &[Option<usize>]| -> Option<f64> {
        let (mut s, mut m) = (0.0, 0);
        for (a, b) in x.iter().zip(y) {
            if let (Some(a), Some(b)) = (a, b) {
                s += matrix.score(*a, *b);
                m += 1;
            }
        }
        (m > 0).then(|| s / m as f64)
    };
    let lag_scores = |order: &[usize]| -> Vec<f64> {
        (1..=3)
            .map(|k| {
                let v: Vec<f64> = (0..n.saturating_sub(k))
                    .filter_map(|i| pair(&grid[order[i]], &grid[order[i + k]]))
                    .collect();
                if v.len() < 2 {
                    f64::NEG_INFINITY
                } else {
                    v.iter().sum::<f64>() / v.len() as f64
                }
            })
            .collect()
    };
    let gain_of = |s: &[f64], k: usize| s[k - 1] - s[0];
    let identity: Vec<usize> = (0..n).collect();
    let scores = lag_scores(&identity);
    // Need at least two full super-units, and the best lag beyond 1
    let k = (2..=3)
        .filter(|&k| n >= 2 * k + 2)
        .max_by(|&a, &b| scores[a - 1].partial_cmp(&scores[b - 1]).unwrap())?;
    let gain = gain_of(&scores, k);
    if gain <= 0.0 {
        return None;
    }
    // Permutation test of the unit order: 200 shuffles, tenfold more while
    // extreme, then the tail extrapolated
    let mut rng = Rng::new(0x5EED + n as u64);
    let mut order = identity.clone();
    let test = permutation_p(gain, 200, 2000, || {
        rng.shuffle(&mut order);
        gain_of(&lag_scores(&order), k)
    });
    let p = test.p;
    let pattern = (0..n).map(|i| (b'a' + (i % k) as u8) as char).collect();
    let mut f = [0.0; 20];
    for a in grid.iter().flatten().flatten() {
        f[*a] += 1.0;
    }
    let total: f64 = f.iter().sum::<f64>().max(1.0);
    f.iter_mut().for_each(|x| *x /= total);
    let baseline = expected_score(&f, &f, matrix);
    let period = grid.first().map_or(0, |u| u.len());
    let shifted: Vec<f64> = (1..period)
        .filter_map(|r| {
            let v: Vec<f64> = (0..n - 1)
                .filter_map(|i| {
                    let rotated: Vec<Option<usize>> =
                        (0..period).map(|c| grid[i + 1][(c + r) % period]).collect();
                    pair(&grid[i], &rotated)
                })
                .collect();
            (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64)
        })
        .collect();
    let out_of_register = shifted.iter().sum::<f64>() / shifted.len().max(1) as f64;
    let register_gain = scores[0] - out_of_register;
    Some(SuperUnit {
        k,
        scores,
        gain,
        p,
        baseline,
        register_gain,
        pattern,
        draws: test.draws,
        extrapolated: test.extrapolated,
    })
}

/// Score of each unit against the alignment's profile: expected
/// substitution scores of its matched residues, less gap costs for its
/// insertions and for columns it skips. Above 0 a unit looks like the
/// profile; random sequence scores below 0.
pub fn unit_scores(
    alignment: &Alignment,
    residues: &[u8],
    matrix: &Matrix,
    s: &AlignSettings,
) -> Vec<f64> {
    let scores = column_scores(&alignment.profile, matrix);
    let n = alignment.units.len();
    let mut total = vec![0.0; n];
    let mut matched = vec![vec![false; alignment.period]; n];
    let mut previous_inserted = false;
    for (pl, &r) in alignment.places.iter().zip(residues) {
        if pl.inserted {
            total[pl.unit] -= if previous_inserted {
                s.gap_extend
            } else {
                s.gap_open
            };
        } else {
            total[pl.unit] += index(r).map_or(0.0, |a| scores[pl.column][a]);
            matched[pl.unit][pl.column] = true;
        }
        previous_inserted = pl.inserted;
    }
    // Skipped columns inside a unit (not the ragged ends of the region)
    for (u, cols) in matched.iter().enumerate() {
        if u == 0 || u + 1 == n {
            continue;
        }
        let missing = cols.iter().filter(|m| !**m).count();
        if missing > 0 {
            total[u] -= s.gap_open + s.gap_extend * (missing - 1) as f64;
        }
    }
    total
}

/// Grow a seed region (1-based, inclusive) into a gapped cassette: align a
/// window of up to `reach` periods either side (within `lo..=hi`), then keep
/// the run of units around the seed that score above background against
/// the unit profile, allowing one weak unit between good ones. Returns the
/// grown region's bounds.
#[allow(clippy::too_many_arguments)]
pub fn grow(
    seq: &[u8],
    lo: usize,
    hi: usize,
    seed: (usize, usize),
    period: usize,
    reach: usize,
    matrix: &Matrix,
    s: &AlignSettings,
) -> Option<(usize, usize)> {
    let from = seed.0.saturating_sub(reach * period).max(lo);
    let to = (seed.1 + reach * period).min(hi);
    let residues = &seq[from - 1..to];
    let a = align(residues, from, period, matrix, s)?;
    let scores = unit_scores(&a, residues, matrix, s);
    let centre = (seed.0 + seed.1) / 2;
    let middle = a
        .units
        .iter()
        .position(|u| u.start <= centre && centre <= u.end)?;
    // A unit is good if it scores above background and at least 30% of
    // the median of the seed's own units, so growth stops at flanks that
    // only share the repeat's composition
    let mut inside: Vec<f64> = a
        .units
        .iter()
        .zip(&scores)
        .filter(|(u, _)| u.start >= seed.0 && u.end <= seed.1)
        .map(|(_, &s)| s)
        .collect();
    inside.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let floor = inside
        .get(inside.len() / 2)
        .map_or(0.0, |m| 0.3 * m.max(0.0));
    let good = |u: usize| scores[u] > floor;
    if !good(middle) {
        return None;
    }
    // Extend while units are good, bridging single weak units
    let mut first = middle;
    while first > 0 && (good(first - 1) || (first >= 2 && good(first - 2))) {
        first -= if good(first - 1) { 1 } else { 2 };
    }
    let mut last = middle;
    while last + 1 < a.units.len()
        && (good(last + 1) || (last + 2 < a.units.len() && good(last + 2)))
    {
        last += if good(last + 1) { 1 } else { 2 };
    }
    Some((a.units[first].start, a.units[last].end))
}

/// How far a region's gapped alignment at `period` beats the same residues
/// shuffled and aligned the same way: a z-score over `n` shuffles
/// A region's gapped alignment against shuffles of its residues: the z of
/// the score against the first batch of shuffles (for ranking candidates)
/// and a permutation p-value (adaptive, with the tail extrapolated past the
/// draws)
#[derive(Debug, Clone, Copy)]
pub struct GappedTest {
    pub z: f64,
    pub p: crate::stats::PermutationP,
}

/// Test a region's gapped alignment at `period` against `first` shuffles,
/// tenfold more while extreme, up to `max`
pub fn gapped_test(
    residues: &[u8],
    period: usize,
    matrix: &Matrix,
    s: &AlignSettings,
    rng: &mut Rng,
    first: usize,
    max: usize,
) -> Option<GappedTest> {
    let observed = align(residues, 1, period, matrix, s)?.score;
    let mut shuffled = residues.to_vec();
    let mut null: Vec<f64> = Vec::new();
    let p = permutation_p(observed, first, max, || {
        rng.shuffle(&mut shuffled);
        let v = align(&shuffled, 1, period, matrix, s).map_or(f64::NEG_INFINITY, |a| a.score);
        null.push(v);
        v
    });
    // z from the first batch only, so candidates that drew more shuffles
    // stay comparable with those that drew fewer
    let finite: Vec<f64> = null
        .into_iter()
        .take(first.max(2))
        .filter(|v| v.is_finite())
        .collect();
    if finite.len() < 2 {
        return None;
    }
    let mean = finite.iter().sum::<f64>() / finite.len() as f64;
    let sd =
        (finite.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (finite.len() - 1) as f64).sqrt();
    Some(GappedTest {
        z: (observed - mean) / sd.max(1e-9),
        p,
    })
}

pub fn gapped_z(
    residues: &[u8],
    period: usize,
    matrix: &Matrix,
    s: &AlignSettings,
    rng: &mut Rng,
    n: usize,
) -> f64 {
    let Some(observed) = align(residues, 1, period, matrix, s) else {
        return f64::NEG_INFINITY;
    };
    let mut shuffled = residues.to_vec();
    let null: Vec<f64> = (0..n)
        .filter_map(|_| {
            rng.shuffle(&mut shuffled);
            align(&shuffled, 1, period, matrix, s).map(|a| a.score)
        })
        .collect();
    if null.len() < 2 {
        return f64::NEG_INFINITY;
    }
    let mean = null.iter().sum::<f64>() / null.len() as f64;
    let sd =
        (null.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (null.len() - 1) as f64).sqrt();
    (observed.score - mean) / sd.max(1e-9)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::Rng;

    fn random(rng: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).map(|_| ALPHABET[rng.below(20)]).collect()
    }

    #[test]
    fn cuts_exact_repeats_into_units() {
        let region = b"YSPTSPS".repeat(10);
        let a = align(
            &region,
            101,
            7,
            &Matrix::edssmat62(),
            &AlignSettings::default(),
        )
        .unwrap();
        assert!((9..=11).contains(&a.units.len()), "{:?}", a.units);
        // Every unit (bar possibly the ends) is 7 residues
        assert!(
            a.units[1..a.units.len() - 1]
                .iter()
                .all(|u| u.end - u.start + 1 == 7),
            "{:?}",
            a.units
        );
        assert!(a.columns.iter().all(|c| c.information > 1.0));
    }

    #[test]
    fn units_of_varying_length_and_a_periodic_motif() {
        // A conserved DPF core with spacers of 3-6 residues
        let mut rng = Rng::new(4);
        let mut region = Vec::new();
        let mut starts = Vec::new();
        for _ in 0..12 {
            starts.push(201 + region.len() + 2);
            region.extend(b"GSDPFAK");
            let spacer = 3 + rng.below(4);
            region.extend(random(&mut rng, spacer));
        }
        let a = align(
            &region,
            201,
            11,
            &Matrix::edssmat62(),
            &AlignSettings::default(),
        )
        .unwrap();
        assert!(
            (11..=13).contains(&a.units.len()),
            "{} units",
            a.units.len()
        );
        let spans: Vec<(usize, usize)> = starts.iter().map(|&s| (s, s + 2)).collect();
        let m = motif_in_cassette("LIG_AP2alpha_2", &spans, &a, 0.1).unwrap();
        assert_eq!(m.kind, MotifKind::Periodic, "{m:?}");
        assert!(m.phase_p < 1e-4 && m.occupancy > 0.8, "{m:?}");
        // Plain modulo misses the phase once unit lengths vary
        assert!(m.modulo_r < m.phase_r, "{m:?}");
        assert_eq!(m.per_unit, 1);
        assert!(m.relative_conservation > 1.0, "{m:?}");
    }

    #[test]
    fn two_motifs_per_unit_are_periodic_at_the_second_harmonic() {
        // As in Eps15: two DPF motifs in each 11 residue unit
        let region = b"DPFVGSDPFKD".repeat(6);
        let a = align(
            &region,
            1,
            11,
            &Matrix::edssmat62(),
            &AlignSettings::default(),
        )
        .unwrap();
        let spans: Vec<(usize, usize)> = (0..6)
            .flat_map(|u| [(1 + 11 * u, 3 + 11 * u), (7 + 11 * u, 9 + 11 * u)])
            .collect();
        let m = motif_in_cassette("LIG_AP2alpha_2", &spans, &a, 0.1).unwrap();
        assert_eq!(m.per_unit, 2, "{m:?}");
        assert_eq!(m.kind, MotifKind::Periodic, "{m:?}");
    }

    #[test]
    fn a_one_off_motif_in_a_repeat() {
        let mut region = b"PTQPVQS".repeat(8);
        region[30..33].copy_from_slice(b"LIG");
        let a = align(
            &region,
            1,
            7,
            &Matrix::edssmat62(),
            &AlignSettings::default(),
        )
        .unwrap();
        let m = motif_in_cassette("X", &[(31, 33)], &a, 0.01).unwrap();
        assert_eq!(m.kind, MotifKind::UnitSpecific);
    }

    #[test]
    fn rayleigh_concentrated_vs_uniform() {
        let (r, p) = rayleigh(&[0.1, 0.12, 0.09, 0.11, 0.1]);
        assert!(r > 0.99 && p < 0.01);
        let uniform: Vec<f64> = (0..8).map(|k| 2.0 * PI * k as f64 / 8.0).collect();
        let (r, p) = rayleigh(&uniform);
        assert!(r < 1e-9 && p > 0.9);
    }

    #[test]
    fn heptads() {
        // GCN4 leucine zipper
        let (score, register) = heptad_score(b"RMKQLEDKVEELLSKNYHLENEVARLKKLVGER");
        assert!(score > 0.3, "{score}");
        // V at a and L at d in "KVEELLS"... check a residue lands on a or d
        assert!(
            matches!(heptad_position(4, register), 'a' | 'd'),
            "{}",
            heptad_position(4, register)
        );
        let (score, _) = heptad_score(b"SPTSPSYSPTSPSYSPTSPSYSPTSPSY");
        assert!(score < 0.2, "{score}");
    }

    #[test]
    fn finds_a_coiled_coil_segment() {
        let mut rng = Rng::new(11);
        let mut seq = random(&mut rng, 80);
        let zipper = b"RMKQLEDKVEELLSKNYHLENEVARLKKLVGER";
        seq.extend(zipper);
        seq.extend(random(&mut rng, 80));
        let found = coiled_coils(&seq, 28, 0.3, 21);
        assert_eq!(found.len(), 1, "{found:?}");
        assert!(found[0].start <= 85 && found[0].end >= 105, "{found:?}");
    }

    fn mutate(unit: &str, rng: &mut Rng, rate: usize) -> String {
        unit.bytes()
            .map(|c| {
                if rng.below(100) < rate {
                    ALPHABET[rng.below(20)] as char
                } else {
                    c as char
                }
            })
            .collect()
    }

    #[test]
    fn cassettes_of_the_same_unit_are_similar() {
        let m = Matrix::edssmat62();
        let s = AlignSettings::default();
        let mut rng = Rng::new(3);
        let build = |unit: &str, n: usize, rng: &mut Rng| -> String {
            (0..n).map(|_| mutate(unit, rng, 10)).collect()
        };
        let a1 = build("YSPTSPS", 8, &mut rng);
        // The same unit read from a different starting point
        let a2 = build("TSPSYSP", 7, &mut rng);
        let b = build("DPFGSAK", 8, &mut rng);
        let al = |x: &str| align(x.as_bytes(), 1, 7, &m, &s).unwrap();
        let (x, y, z) = (al(&a1), al(&a2), al(&b));
        let same = profile_similarity(&x.profile, &y.profile, &m);
        let different = profile_similarity(&x.profile, &z.profile, &m);
        assert!(same > 0.6, "same unit {same}");
        assert!(different < 0.3, "different units {different}");
    }

    #[test]
    fn alternating_unit_subtypes_are_found() {
        let m = Matrix::edssmat62();
        let s = AlignSettings::default();
        let mut rng = Rng::new(5);
        let seq: String = (0..12)
            .map(|i| mutate(if i % 2 == 0 { "YSPTSPS" } else { "YKPEKPE" }, &mut rng, 5))
            .collect();
        let a = align(seq.as_bytes(), 1, 7, &m, &s).unwrap();
        let sub = unit_subtypes(&a, seq.as_bytes(), &m).expect("subtypes");
        assert_eq!(sub.k, 2, "{sub:?}");
        assert!(sub.p <= 0.01, "{sub:?}");
        // Uniform units: no pattern
        let seq: String = (0..12).map(|_| mutate("YSPTSPS", &mut rng, 10)).collect();
        let a = align(seq.as_bytes(), 1, 7, &m, &s).unwrap();
        assert!(unit_subtypes(&a, seq.as_bytes(), &m).map_or(true, |u| u.p > 0.01));
    }

    #[test]
    fn irregular_unit_subtypes_are_found() {
        let m = Matrix::edssmat62();
        let s = AlignSettings::default();
        let mut rng = Rng::new(9);
        let order = "aaababaabbabbaab";
        let seq: String = order
            .chars()
            .map(|t| mutate(if t == 'a' { "YSPTSPS" } else { "YKPEKPE" }, &mut rng, 5))
            .collect();
        let a = align(seq.as_bytes(), 1, 7, &m, &s).unwrap();
        let t = unit_types(&a, seq.as_bytes()).expect("subtypes");
        assert_eq!(t.types, 2, "{t:?}");
        assert!(t.p <= 0.01 && t.regular.is_none(), "{t:?}");
        // Same partition as built, up to naming and partial end units
        let found: Vec<char> = t.pattern.chars().collect();
        let built: Vec<char> = order.chars().collect();
        let agree = found
            .iter()
            .zip(&built)
            .filter(|(f, b)| **f != '.' && (**f == 'a') == (**b == 'a'))
            .count();
        let disagree = found.iter().zip(&built).filter(|(f, _)| **f != '.').count() - agree;
        assert!(agree.min(disagree) <= 1, "{} vs {}", t.pattern, order);
        // Uniform units: no significant subtypes
        let seq: String = (0..16).map(|_| mutate("YSPTSPS", &mut rng, 10)).collect();
        let a = align(seq.as_bytes(), 1, 7, &m, &s).unwrap();
        assert!(unit_types(&a, seq.as_bytes()).map_or(true, |t| t.p > 0.01));
    }

    #[test]
    fn phase_tolerates_jiggle_and_knows_rarity() {
        let at = |unit: usize, column: usize| Place {
            unit,
            column,
            inserted: false,
        };
        // Phactr1's RPEL triple: columns 10, 10, 11 of a 38-residue unit in
        // 3 of 4 units, for a motif expected 0.004 times by chance
        let rpel = [at(1, 10), at(2, 10), at(3, 11)];
        let t = phase_test(&rpel, 38, 4, 0.004);
        assert!(t.p < 1e-6, "{t:?}");
        assert_eq!((t.units_in, t.exact), (3, false), "{t:?}");
        // The same positions for a common motif (expected 4 times): weak
        let t = phase_test(&rpel, 38, 4, 4.0);
        assert!(t.p > 0.05, "{t:?}");
        // Exactly one column
        let t = phase_test(&[at(0, 5), at(1, 5), at(2, 5)], 38, 3, 0.01);
        assert!(t.exact && t.width == 1, "{t:?}");
        // Jiggling by up to 2 columns over 8 units is still in phase, and
        // described as such
        let jiggled: Vec<Place> = [20, 21, 19, 22, 20, 18, 21, 20]
            .iter()
            .enumerate()
            .map(|(u, &c)| at(u, c))
            .collect();
        let t = phase_test(&jiggled, 40, 8, 1.0);
        assert!(
            t.p < 1e-4 && !t.exact && t.width >= 3 && t.units_in == 8,
            "{t:?}"
        );
        // Spread across the unit: no phase
        let spread: Vec<Place> = [2, 12, 25, 33, 7, 18]
            .iter()
            .enumerate()
            .map(|(u, &c)| at(u, c))
            .collect();
        assert!(phase_test(&spread, 40, 6, 3.0).p > 0.05);
    }

    #[test]
    fn history_finds_inherited_lost_and_gained_motifs() {
        // Eight copies of YSPTSPS; copy 3 has lost its Y (FSPTSPS), copy 5
        // has gained a second Y at column 4 (YSPTYPS)
        let units: Vec<&[u8]> = vec![
            b"YSPTSPS", b"YSPTSPS", b"YSPTSPS", b"FSPTSPS", b"YSPTSPS", b"YSPTYPS", b"YSPTSPS",
            b"YSPTSPS",
        ];
        let seq: Vec<u8> = units.concat();
        let a = align(&seq, 1, 7, &Matrix::edssmat62(), &AlignSettings::default()).unwrap();
        // "Motif": a Y (sites as 1-residue spans at every Y)
        let spans: Vec<(usize, usize)> = seq
            .iter()
            .enumerate()
            .filter(|(_, &r)| r == b'Y')
            .map(|(i, _)| (i + 1, i + 1))
            .collect();
        let m = motif_in_cassette("Y", &spans, &a, 0.5).unwrap();
        let y_column = (0..7).find(|&c| a.columns[c].consensus == b'Y').unwrap();
        let h = history(&m, &a, &seq, &[y_column]);
        let copy_of = |pos: usize| a.place(pos).unwrap().unit;
        assert_eq!(h.lost, vec![copy_of(22)], "{h:?}");
        assert_eq!(h.gains.len(), 1, "{h:?}");
        assert_eq!((h.gains[0].start, h.gains[0].changes), (40, 1), "{h:?}");
        let mut m = m;
        m.classify(h);
        assert_eq!(m.kind, MotifKind::Periodic);
        assert_eq!(m.missing_units, vec![copy_of(22)]);
        // A poly-proline run: a P matches at every column, so it is
        // throughout the unit, not a place in it
        let poly = b"PPAPPGPPAPPGPPAPPGPPAPPG".to_vec();
        let a = align(&poly, 1, 6, &Matrix::edssmat62(), &AlignSettings::default()).unwrap();
        let spans: Vec<(usize, usize)> = poly
            .iter()
            .enumerate()
            .filter(|(_, &r)| r == b'P')
            .map(|(i, _)| (i + 1, i + 1))
            .collect();
        let mut m = motif_in_cassette("P", &spans, &a, 10.0).unwrap();
        let p_columns: Vec<usize> = (0..6).filter(|&c| a.columns[c].consensus == b'P').collect();
        let h = history(&m, &a, &poly, &p_columns);
        m.classify(h);
        assert_eq!(m.kind, MotifKind::Throughout, "{m:?}");
    }
}
