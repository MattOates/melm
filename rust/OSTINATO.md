# ostinato

*An ostinato is a motif or phrase repeated persistently through a piece of
music, with variation around it.*

`ostinato` finds the ELM motifs that recur through a protein, the units
that carry them, and the exceptions. It works from sequence alone. Per
protein it reports:

- **repeat cassettes**: the sequence repeats, units aligned with gaps,
  carrying an ELM class in phase with the unit;
- **plain repeats** and **structured repeats**;
- **motif-anchored arrays**: an ELM class held at many sites where the
  sequence does not repeat;
- **low-complexity tracts** and **coiled coils**;
- an **end-to-end architecture** of the protein.

It is a separate binary from `melm`, whose command line stays the same as
the Perl version.

    cd rust && cargo build --release
    ./target/release/ostinato PROTEINS.fasta [--library LIB.json] [--disorder SCORES.tsv] \
        [--threshold Z] [--tsv DIR] [--json DIR] [--include-ordered] [--all-repeats]
    ./target/release/ostinato bench stats LIBRARY.json INSTANCE_PROTEINS.fasta   # BENCHMARK.md
    ./target/release/ostinato bench clusters PROTEINS.fasta [--library LIB.json]
    python3 dev/plot-cassette.py DIR/*.json --out PNG_DIR   # figures from --json (matplotlib)

This document records how the method was built up, step by step, with what
each step found on test proteins and on the 2,728 proteins ELM annotates.
Later sections revise earlier ones: the periodogram below is now only the
seed for gapped repeat detection.

## The periodogram (`src/repeats.rs`): seeds for repeat detection

- **Substitution-aware autocorrelation.** For each lag `d` and position, sum
  the substitution scores S(x_j, x_{j+d}) of residue pairs in a window
  around the position: how well the sequence there lines up with itself
  shifted by `d`. With an identity matrix this is ordinary autocorrelation.
  The default matrix is **EDSSMat62** (Trivedi & Nagarajaram 2019, built
  from disordered regions; CC BY 4.0, bundled in `data/`), which credits the
  substitutions diverged repeat copies tolerate.
- **Composition correction.** Low-complexity sequence matches itself at
  every lag, so each window's score is compared with its expectation under
  the window's own composition (mean and variance of S for independent
  residues), giving a z-score. Only periodicity beyond composition counts.
- **Length tolerance.** Unit lengths vary, smearing a period over nearby
  lags, so significance uses the best z within ±15% of a lag.
- **Period choice.** z grows with window size (windows span ±1.5 periods),
  so the period is chosen by effect size (excess score per pair): the
  shortest peak lag within 80% of the best, so period p isn't reported as
  2p or 3p.
- **Calibration.** The threshold is the 99.9th percentile of the best z per
  position over 20 block shuffles (blocks of 40, keeping local composition)
  of every input protein.
- **Regions.** Runs above threshold are split into cassettes by local
  period: each position's period is smoothed by a vote of its neighbours
  (±10 residues), runs of the same period (within 15%) become segments, and
  adjacent segments whose periods are harmonics (p and 2p or 3p) are
  rejoined, since one cassette's period estimate can flip to a harmonic.
  Each segment is then trimmed to where its period itself is significant
  (long-lag windows otherwise "see" a repeat from outside it), spanning at
  least 1.5 periods. Without the split, adjacent or interleaved cassettes of
  different periods merged into one region with the majority period.

## First results

Threshold z = 4.6 (99.9th percentile of the shuffled null).

| protein | region | period | what it is |
|---|---|---|---|
| RPB1_HUMAN | 1600-1961 | 7 | RNA polymerase II CTD heptads (YSPTSPS) |
| NSP1_YEAST | 272-581 | 19 | FxFG repeats (`KPAFSFGA...`) |
| NSP1_YEAST | 66-98 | 10 | N-terminal FG repeats |
| PAN1_YEAST | 463-494 | 7 | `PQTTGMM` repeats |
| PAN1_YEAST | 1079-1133 | 6 | `TQPVQP` repeats |
| EPS15_HUMAN | 49-234 | 97 | the three EH domains (folded tandem repeats) |
| EPS15_HUMAN | 618-643 | 11 | part of the DPF (AP2 binding) cluster |
| EP15R_HUMAN | 627-646 | 11 | DPF cluster |
| EP15R_HUMAN | 480-497 | 7 | probably a coiled-coil heptad |
| PEX5_ARATH | 581-678 | 34 | TPR domain |
| NRIP1_HUMAN, APC_HUMAN, LYSC_HUMAN | none | | LYSC is a folded control |

With an identity matrix the near-exact repeats are found too, but not the
diverged EH domains or the Eps15R heptad: the disorder matrix helps where
copies have drifted.

## What it shows

1. **Sequence cassettes are found cleanly**, with the right period and
   boundaries, including periods that wobble (CTD, FG repeats).
2. **It also finds folded tandem repeats** (EH domains, TPRs) and coiled-coil
   heptads. They're real periodicity but not disordered landing strips, so
   later steps should separate them (they're higher complexity, and a
   disorder predictor would mark them ordered).
3. **Most landing strips aren't sequence repeats.** Eps15's 15 AP2-binding
   DPF/DPW motifs, PEX5's 9 Pex14-binding WxxxF/Y motifs, NRIP1's 10 LxxLL
   boxes, Pan1's 11 LxxQxTG motifs and APC's β-catenin repeats sit in
   spacers that don't resemble each other, so self-similarity barely sees
   them. They're repeats of the *motif*, not of the sequence.

## Motif-level clustering (`src/clusters.rs`, `ostinato bench clusters`)

Landing strips are repeats of a *motif*, not of the sequence, so this looks
at where matches of one ELM class fall. Overlapping matches are merged into
sites; every run of consecutive sites (spanning at most 1,500 residues) is
scored by the Poisson tail of its sites against the class's expected match
count over the span (exact per-position probabilities under the protein's
composition, from `stats.rs`), keeping the best run; that best score is
calibrated against 49 whole-protein and 49 block shuffles.

    ./target/release/ostinato bench clusters PROTEINS.fasta [--library LIB.json]

On the test proteins it recovers the landing strips periodicity missed:
all 15 Eps15 and 21 Eps15R AP2-binding DPF sites, the 9 NRIP1 LxxLL boxes,
all 9 PEX5 Pex14-binding WxxxF/Y instances, Pan1's LxxQxTG motifs (all 11
annotated) and Nsp1's KPAFS FG repeats.

**Benchmark** over the 2,728 ELM instance proteins (1 min 45 s on 4
cores): 74,262 (protein, class) pairs with at least 3 sites, of which 153
have at least 3 true positive instances (positives; pairs with none are
negatives, 1-2 are left out).

| score | AUC | AP | AUC, no MOD_N-GLC_1 | AP, no MOD_N-GLC_1 |
|---|---|---|---|---|
| number of sites | 0.465 | 0.002 | 0.444 | 0.001 |
| sites / expected (whole protein) | 0.886 | 0.192 | 0.900 | 0.218 |
| cluster score (best run's Poisson tail) | 0.893 | 0.096 | 0.920 | 0.103 |
| shuffle p, whole protein | 0.857 | 0.007 | 0.879 | 0.007 |
| shuffle p, block | 0.866 | 0.009 | 0.881 | 0.009 |

AP's chance baseline is about 0.002. Raw counts are worse than chance:
permissive patterns, not landing strips, have the most matches. The
composition-corrected scores work well: the cluster score ranks best
(AUC 0.92) and whole-protein enrichment has the best precision at the top
(AP 0.22). For positives, 90-94% of annotated instances fall inside the
best cluster, so it locates the strip. Shuffle p-values (floor 0.02 with 49
shuffles) tie heavily, so they suit thresholding, not ranking.

## How the two relate

Comparing sequence periodicity with motif clustering on the same proteins
suggests four classes:

1. **Motifs inside cassettes**: a motif cluster within a repeat region,
   recurring at its period (Nsp1 KPAFS every ~19 in the period 19 region;
   Pan1 LxxQxTG sites 7 apart in the PQTTGMM cassette). The motif is part
   of the duplicated unit.
2. **Landing strips without sequence repeats**: the motif recurs, the
   spacer doesn't (NRIP1 LxxLL, PEX5 WxxxF/Y; Eps15 DPF mostly, with one
   short cassette-like stretch).
3. **Repeats without motif enrichment**: folded tandem repeats (EH, TPR),
   coiled-coil heptads, and unexplained low-complexity cassettes, which are
   candidates for unannotated motifs.
4. **One-off motifs** in or beside repeat regions, often where a unit
   departs from the consensus.

Different classes also co-cluster, either on the same residues (overlapping
patterns, e.g. Eps15's AP2 DPF and BRCT SxxF both hitting SDPF: pattern
redundancy) or interleaved on distinct sites (Nsp1 KPAFS and KPxEK:
possibly multivalent binding of several partners).

Ways to measure the relationship: overlap of cluster and repeat region;
**phase coherence** (site positions modulo the period as angles, with a
Rayleigh test: concentrated phases mean the motif sits at a fixed place in
the unit); spacing as a multiple of the period; occupancy per unit once
units are cut; and co-clustering split by shared versus distinct sites.

## Cassette and landing strip report (`ostinato`)

    ./target/release/ostinato PROTEINS.fasta [--library LIB.json] [--disorder SCORES.tsv] \
        [--tsv DIR] [--json DIR] [--include-ordered] [--all-repeats]
    python3 dev/plot-cassette.py DIR/*.json --out PNG_DIR     # cartoons (needs matplotlib)

Joins both analyses, per protein and per cassette:

1. **Disorder first** (`src/disorder.rs`): FoldIndex (Prilusky et al. 2005;
   2.785<H> - |<R>| - 1.151, Kyte-Doolittle hydropathy rescaled 0-1, window
   51) or imported per-residue scores (`--disorder`: protein, position,
   score 0-1, e.g. from AIUPred, metapredict or 1 - pLDDT/100). FoldIndex
   misjudges uncharged low-complexity sequence, so a repeat counts as
   **structured** (and is skipped) only if it is predicted ordered *and* its
   windowed complexity is at least 0.66: on the test proteins folded repeat
   domains (TPR, EH, lysozyme) were 0.70-0.72 and every disordered cassette
   0.43-0.62. That threshold is a heuristic from a handful of proteins.
2. **Coiled coils** (`cassettes::coiled_coils`): 35 residue windows scored
   by the best heptad register's hydrophobic fraction at whichever of a and
   d has less, above the window's overall fraction; threshold from block
   shuffles (99.9th percentile, at least 0.25). Segments predicted ordered
   with high complexity are labelled as possible folded-domain helices. For
   each segment, modification (MOD_) sites are given their heptad position
   (a/d core, e/g flanking salt bridges, b/c/f surface) and overlapping
   motif clusters are listed, to explore phosphorylation-regulated coiled
   coils. Found APC's N-terminal coiled coil (3-57), Eps15's (344-493),
   part of Eps15R's and Nsp1's C-terminal one.
3. **Cassettes** are cut into units by wraparound alignment against a
   circular profile of the period (EDSSMat62, gap open 8, extend 1, profile
   refined 4 times, rotated so units break at the most variable column).
   Each ELM class with sites in the cassette is placed in the unit:
   - **occupancy**: units carrying it;
   - **phase coherence**: a Rayleigh test on site positions in the unit as
     angles, at harmonics 1-3 (so two motifs per unit, as in Eps15's
     `DPFxxSDPF`, are coherent at harmonic 2), Bonferroni corrected; from
     the alignment and, for comparison, from position modulo the period
     (which loses the phase once unit lengths vary);
   - **spacing** in periods, and **agreement across units** of the covered columns
     relative to the cassette;
   - **kind**: periodic (coherent, at least half the units), degenerate
     (coherent, 20-50%), unit variant (coherent, a small subset: a unit
     subtype, like the CTD's lysine-containing distal heptads), unit-specific
     (one or two units: one-offs) or scattered. Coherence also accepts very
     tight phase (R ≥ 0.9, p ≤ 0.05), since short cassettes have little power.
   A text cartoon shows consensus, agreement across units, occupancy, insertion hot
   spots, a coverage track per motif class and the units laid out by
   column; `dev/plot-cassette.py` draws the same as a figure.
4. **Motif clusters** (block-shuffle p ≤ 0.05, in disordered or
   low-complexity sequence or coiled coils) are related to cassettes: in a
   cassette and in phase, in phase in some units or a unit variant, a
   landing strip containing a cassette, partly in a cassette, or a landing
   strip with no sequence repeat; with spacing in periods.
5. **Co-clustering**: overlapping clusters of different classes, split into
   the same sites (overlapping ELM patterns), partly the same, or
   interleaved distinct sites (possibly several partners).

TSV output (`--tsv`): `cassettes.tsv`, `cassette_motifs.tsv`, `clusters.tsv`,
`coclusters.tsv`, `coiled_coils.tsv`; JSON (`--json`): one file per cassette
with the aligned units and motif placements.

Examples from the test proteins:

- **RNA Pol II CTD** (1601-1960): 51 heptad units; SH3 and CK1 site patterns
  periodic at 3 per unit (the SP/TP/SP of YSPTSPS); CDK SPK and SH3 class 1
  sites a unit variant in 8-9 distal heptads.
- **Nsp1 FxFG domain** (272-581): 17 units of 19; the KPAFSFGA core periodic
  in 14, a KPxEK motif periodic in 11, SH3 sites in alternate units (a
  higher-order repeat of two unit subtypes), TRAF6 sites as one-offs.
- **Eps15 / Eps15R**: AP2 DPF landing strips (15 and 21 sites) each
  containing a short cassette with two DPF per 11 residue unit.
- **Pan1 TQPVQP cassette**: a near-perfect repeat with no ELM motif, a
  candidate for an unannotated one.

## Two kinds of motif repetition: repeat cassettes and motif-anchored arrays

Every comparison here is *within one protein*: between the copies of a
unit or motif, or against random positions in the same protein. "Shared"
or "repeated" means preserved across the copies in this protein, not
conserved between species. Evolutionary conservation is a separate
question that needs orthologues.

Proteins hold motifs repeatedly in two different ways, and the report
calls them separately:

- **Repeat cassettes** (sequence-based): the units align to each other,
  linkers included, so the sequence itself repeats. These are detected by
  gapped self-alignment, so units may differ in length.
- **Motif-anchored arrays** (motif-based): an ELM class held at many sites
  in disorder at varying spacing, with little sequence in common between
  sites. This is disorder with the motifs selectively maintained, not a
  repeat.

### Gapped repeat detection

The ungapped periodogram compares residue j with j+d at a fixed lag, so it
loses repeats whose units vary in length: each indel shifts the phase.
It now only proposes **seeds**, at 80% of its threshold. Each seed is then
handled as follows:

1. **Grown by gapped alignment.** The wraparound alignment (affine gaps)
   is run over the seed and up to 3 periods either side. The run of units
   around the seed whose score against the unit profile is above
   background, and at least 30% of the seed units' median, is kept, with
   single weak units bridged. Growth only extends a seed, never shrinks
   it.
2. **Tried at several periods.** Periods within 25% of the seed's are
   tried, since unit lengths vary. The seed's own period wins unless
   another is clearly better.
3. **Tested.** The region is kept if its gapped alignment score beats 20
   shuffles of its own residues, realigned the same way, by z ≥ 4.
4. **Resolved against overlaps.** Overlapping candidates of similar period
   (within 30%) are merged when the union scores at least as well, since an
   array whose seeds were split by length variants is one cassette.
   Otherwise the higher z wins, and small overlaps between neighbours are
   split at the midpoint.

Tracts (homopolymers, 2-3 residue repeats) still come straight from the
periodogram, because shuffling a homopolymer changes nothing.

Effect on the synthetic tests:

- SYN8, 9 units of an 11-residue unit with 1-3 residue indels, was
  missed completely before and is now found (88-181, period 11).
- SYN6's interleaved subtype order now matches the construction exactly.
- SYN7's mixed 7/11-residue units are covered by one cassette.

Effect on real proteins:

- **Nsp1** is one cassette (71-599, period 19). It runs from the NxFG
  repeats through the transition zone, where FxFG-type units appear among
  NxFG-type ones, into the regular FxFG array, and those units come out
  as an interleaved subtype mixture.
- **Q8I492**'s 33-residue units and their 25-residue deletion variants
  now align as one cassette, where they were separate groups C D C.
- **Phactr1**'s RPEL cassette keeps all four units.

The composite-unit test now asks that neighbouring sub-units be similar
*in register*: one EDSSMat62 unit per residue better column against column
than shifted. That separates SYN5's YSPTSPS/YKPEKPE sub-units (gain 1.97)
from SYN3's unrelated halves (0.92), where the earlier composition-based
cut-off was fragile.

### Motif-anchored arrays

A motif cluster (landing strip) is an array when all of these hold:

- it has at least 4 sites;
- the sites are far beyond the class's expected matches (Poisson tail p ≤
  10⁻⁵; short patterns that composition makes common, such as S/T-P, RR/KR
  and SG, cluster weakly everywhere in disorder);
- its median gap is at most 30 residues;
- fewer than half its sites lie in repeats.

The sites themselves must be mostly predicted disordered. A cluster
spanning folded domains can otherwise pass on its average: CAC1A's
`FLGLF` sites in its transmembrane helices did.

Each array is described by:

- **Spacing**: regular, in close runs separated by longer gaps (e.g. DPF
  pairs), or irregular, with the gap range.
- **Flanking sequence shared across copies**: the 6 residues before and after each site,
  scored as mean column information against the same number of anchors
  placed at random in the same stretch (200 draws). Below p ≤ 0.05 the
  flanking sequence counts as repeated across the copies. A flank consensus is
  shown, and when flanks are shared, any sites whose flanks are unlike the
  rest.
- **Shared sites**: classes whose arrays mostly share sites are listed
  once ("same sites as ...").
- **Structural context shared across copies** (`src/context.rs`): whether
  the physico-chemistry around the sites repeats from copy to copy even
  where the residues do not. The
  per-residue tracks are Kyte-Doolittle hydropathy, charge, helix
  propensity (Pace & Scholtz), strand propensity (Chou & Fasman), Pro/Gly
  and predicted disorder, standardised over the protein. Each is averaged
  in 2 bins of 4 residues either side of each site. The dispersion between
  sites (mean squared difference of these profiles over all pairs) is
  compared with 200 draws of random anchor points in the same stretch.
  Two leaks had to be closed to keep the test honest:
  - smoothing spread the motif's own residues into its flanks;
  - random anchors' flanks often hold other sites while real sites'
    flanks never do.

  The profiles are therefore unsmoothed bin averages, and all sites'
  residues are masked to the protein mean. On background flanks the test
  then calls p ≤ 0.05 at about the nominal rate.

Together these give the classification:

| | motifs | sequence | structure |
|---|---|---|---|
| **repeat cassette** | repeat in phase | the sequence repeats: units align | repeats with the units |
| **array: structure repeats, sequence does not** | repeat | flanks differ between copies | repeats across copies |
| **array: flanking sequence repeats** | repeat | flanks repeat (an extended motif); linkers do not | either |
| **array: motif only** | repeat | does not repeat | does not repeat: motifs maintained in otherwise unrelated disorder |

For cassettes, structure is not tested separately. Propensities computed
from the same residues that align would agree by construction, so a real
test needs structure from outside the sequence (e.g. AlphaFold pLDDT or
secondary structure, imported per residue as disorder scores are).

On the ELM proteins there are 87 arrays with mostly disordered sites:

| class | arrays |
|---|---|
| motif only | 71 |
| flanking sequence repeats, structural context does not | 13 |
| flanking sequence and structural context repeat | 2 (ANK2's Pin1 sites, an RGG array) |
| structural context repeats, sequence does not | 1 (YEN1's Cdc14 SPxK sites) |

YEN1's sites have hydrophobic/basic flanks around varied residues
(`[ILVM][KR]S SPLK R..[ILVM]`); Yen1 is a known Cdc14 substrate. The RGG
array (Q6T6K0, `GEGGYR GGRGG`, every 11 residues) is really a sequence
repeat. The tract rule took it because it is more than half glycine, so
the rule could do with exempting tracts whose unit carries an in-phase ELM.

Arrays appear in a report section and the linear summary, in the JSON, and
in the plot as a dark blue cluster span. On the ELM proteins, **114 arrays
in 104 proteins**, 18 with flanking sequence shared across copies. The commonest classes are
DOC_WW_Pin1_4 (12), the CDC14/CDK SPxK sites (15), N-glycosylation sites
(6), and LIG_SH2_CRK, profilin, EVH1 and EH (NPF) ligands (5 each).

**Eps15R shows both kinds.** Its AP2 region (599-841) is an array: 21 DPF
sites in close runs, with flanking sequence mildly shared across copies (p 0.03). Within it, the
densest stretch (611-649, `DPF[KQ]xxDPF[KG]x` x 4) is a genuine
11-residue repeat cassette with AP2 in phase. The BRCT, USP7 and other
clusters in the region ride on the same sites.

On the full ELM set (3 min 50 s on 4 threads, up from 1 min 50 s for the
gapped tests), there are 141 ELM cassettes in 116 proteins and 258 plain
repeats.

## Significance throughout: run-wide E-values and false discovery rate

Every call ostinato makes is a test in one of nine families. Each test
yields a p-value, and each family gets E-values and Benjamini-Hochberg
q-values over the whole run. Calls are made at q ≤ 0.05.

| family | statistic and null | resolution |
|---|---|---|
| repeats | gapped wraparound alignment score of the grown seed against shuffles of its residues; p × periods tried (Bonferroni for picking the best period) | 20 shuffles, up to 500 (fewer for long periods: at most 2 million residue x column cells per test), then extrapolated |
| unit subtypes | best k-medoids silhouette against residues shuffled among units within each column | 100 shuffles, up to 1,000 |
| composite units | lag gain against shuffles of the unit order | 200, up to 2,000 |
| motif clusters | best Poisson cluster score against block shuffles (blocks of 40) of the protein, with the candidate classes re-matched | 49, up to 999 |
| array flanking sequence | flank information against random anchors in the stretch | 200, up to 20,000 |
| array structural context | context dispersion against random anchors | 200, up to 20,000 |
| charge clustered / arranged | block count against full / sign-only scrambles | 200, up to 1,000,000 |
| motif phase in cassettes (only with `--motif-stats`; decides nothing) | window binomial tail at the class's expected rate under the cassette's composition | exact |

**Tails.** Beyond the draws, p-values are extrapolated by a chord bound on
the log survival function, which is conservative for log-concave nulls:

- `stats::geometric_tail` for counts, calibrated in `examples/charge_tail.rs`;
- `stats::chord_tail` for continuous scores (sums, optima and Gumbel-like
  maxima).

**Two passes.** Most calls feed others, so the report is built in two
passes. Pass 1 computes, per protein and in parallel, every test
permissively:

- every grown seed;
- for each repeat, both the base alignment and, when its units fall into
  regular subtypes, the alignment grown to the pattern, each with motifs
  placed;
- every candidate cluster;
- an array test for every candidate strip.

Then, over the run:

1. **Stage A** assigns E and q for repeats, subtypes, composites, clusters,
   arrays and charge.
2. **Pass 2a** drops repeats not called, and chooses each cassette's
   alignment: grown when its subtypes are called and regular, with a
   composite when its sub-unit test is called.
3. **Stage B** assigns the phase family over the chosen placements.
4. **Pass 2b** makes every dependent decision: motif kinds, the ELM cassette
   criterion, plain or structured labels and ids, cluster calls and their
   relations to repeats, arrays (cluster called, fewer than half the sites
   in repeats), co-clustering, groups and charge-repeat coverage.

The report prints p, E and q beside each call, and a per-family summary
(tests, calls, E ≤ 0.05) goes to stderr.

**Search space.** `-Z N` / `--search-space N` is a number of *sequences*,
as in HMMER. Each family's tests are scaled by Z / sequences in the run,
so a small run's E- and q-values are on the scale of the full search,
e.g. one D2P2 batch.

**Making this work exposed three problems, now fixed.**

- **Period choice.** Comparing candidate periods after growing each one
  favoured whichever grew furthest (Nsp1 went to period 14, then 21). All
  periods are now compared on the seed region itself, each on its own
  random stream, and the winner is grown. Periods are tried 5% apart, so
  long-period seeds don't cost 75 alignments.
- **Composites of short halves.** At period 10, SYN8's units were called a
  composite of two 5-residue "subtypes". Halves of any unit differ, so
  sub-units must now be at least 6 residues (`MIN_SUB_UNIT`).
- **Reproducibility.** Cluster candidates came out in hash-map order, so
  random streams and tie order varied between runs. They are now sorted,
  and repeated runs give identical output.

**Cost.** The ELM set takes 3 min 15 s on 4 threads, as before. Two
changes made that possible:

- shuffles re-match only the candidate classes (`Assigner::assign_only`);
- the gapped tests are capped by alignment work.

**On the 2,728 ELM proteins:**

| family | tests | called (q ≤ 0.05) | E ≤ 0.05 |
|---|---|---|---|
| repeats | 1,033 | 697 | 236 |
| unit subtypes | 144 | 41 | 9 |
| composite units | 9 | 1 | 1 |
| motif clusters | 8,829 | 4,624 | 123 |
| array flanking sequence | 203 | 77 | 47 |
| array structural context | 203 | 14 | 8 |
| charge blocks clustered | 6,535 | 14 | 0 |
| charge blocks arranged | 6,535 | 0 | 0 |
| motif phase in cassettes | 1,490 | 281 | 98 |

This leaves:

- **83 ELM cassettes** in 70 proteins, down from 141 under per-protein
  thresholds;
- **372 plain repeats** and **225 structured repeats**;
- **84 arrays** in 78 proteins: 72 motif only, 11 with flanking sequence
  repeated, 1 with sequence and structure;
- **15 cassettes with interleaved subtypes**, and 2 proteins with
  interleaved groups.

## Motifs in repeats: described against the consensus unit, not tested

Statistical tests of motifs inside a repeat turned out to answer the wrong
question, for three reasons:

- **Copying makes phase automatic.** Repeats arise by copying a unit, not
  by motifs converging, so a motif in the unit sits at the same place in
  every copy by inheritance. A test of "in phase beyond chance" mostly
  restates that the sequence repeats.
- **Short motifs can't reach significance.** A short motif in a few short
  copies carries a few bits per copy. It cannot reach the kind of
  significance a folded domain does, so a run-wide FDR on phase removes
  biologically clear cases: Phactr1's RPEL triple, exact in 3 of 4 copies,
  has an exact-test p of at best 0.019.
- **The informative motifs are the exceptions.** These are rare motifs
  present in only some copies: gained after duplication, and so more
  likely position-specific or functional. Equally, copies that lost a
  motif the unit carries.

So motifs in repeats are now **described** against the repeat's consensus
unit (`cassettes::history`); no test is made.

- **Inherited.** The class matches the consensus unit (read twice, so
  motifs spanning the unit boundary count). Reported:
  - the consensus column(s);
  - the copies carrying a site within two columns of it;
  - the complete copies (residues in at least 70% of the columns) that
    lost it.
- **Gained.** A site in a copy away from every consensus match. Each gain
  reports:
  - its copy (1-based), position and column, and the matched peptide;
  - how many of its residues differ from the consensus (or are insertions
    relative to it), against how far the copies differ from the consensus
    overall (the copies' divergence: the background for judging whether
    the gain needed unusual change);
  - melm's own score: the probability of the matched peptide from amino
    acid frequencies, and so its expected occurrences in a protein this
    long. For long peptides that probability is dominated by length.
- **Throughout the unit.** Sites start at half or more of the unit's
  columns: the repeat's composition makes the motif common (a PxxP
  pattern in a proline-rich run), rather than a place in the unit carrying
  it. This separates a repeated cassette from a long proline run with a
  motif stuck in it. Runs over half one residue are already low-complexity
  tracts, not cassettes.
- **The phase window.** The window of the unit (exact column, ±1, ±2, or
  about 15% of a long unit) in which most copies carry a site, the
  narrowest such window, described as "exact" or "±k (spread s)". Also
  reported:
  - the concentration: the share of the sites inside that window;
  - the share of the unit's columns used.

Kinds follow from this:

| kind | meaning |
|---|---|
| periodic | inherited, kept by at least half the copies |
| degenerate | inherited, kept by 20-50% of copies, or by at least two |
| unit variant | not in the consensus, gained at one place in at least three copies |
| unit-specific | in one or two copies |
| scattered | no consistent place |
| throughout the unit | composition-driven |

A repeat is an ELM cassette when it has at least two complete copies and a
periodic, degenerate or unit-variant motif.

**Optional statistics** (`--motif-stats`). The window's binomial tail, with
the class's expected rate under the cassette's own composition, is still
computed. With the flag it is printed per motif and given E- and q-values
as a family. The report carries a caveat with it: in a repeat made by
copying, small p-values mostly restate that the sequence repeats and are
not evidence of function. It decides nothing.

On the test proteins:

- **Phactr1:** RPEL is inherited (consensus column 10), exact in 3 of 4
  copies and kept by every complete copy.
- **RNA polymerase II CTD:** the SH3 and Arc patterns are inherited, exact
  in 50-51 of 55 copies, and lost from copies 51 and 54. The known
  lysine-containing distal heptads appear as **gains in copies 33-51**
  (SPTSPK, CDK SPxK; KYSPTSP, SH3 class 1), each 1-3 residues from the
  consensus against 15% background divergence.
- **Eps15R:** DPF pairs are inherited and exact.

On the 2,728 ELM proteins (same run-wide families as above, minus phase),
384 repeats in 313 proteins are ELM cassettes, with 71 plain repeats.
Motif kinds over all cassettes:

| kind | motifs |
|---|---|
| periodic | 1,080 |
| degenerate | 1,363 |
| unit variant | 189 |
| unit-specific | 1,571 |
| throughout the unit | 28 |
| scattered | 25 |

There are 4,143 gains in all. The criterion is now permissive: most
repeats carry some common motif (e.g. a CK2 or proline-directed site) in
their consensus, so "ELM cassette" says little on its own. The motif
descriptions carry the information. Narrowing the criterion, e.g. to
motifs rare per copy, is open.

## Charge patterning: a repeat layer in the charge alphabet (prototype)

Lyons et al. 2023 (*Cell* 186:327) showed that MED1's disordered region
forms condensates that take up positive regulators of transcription. The
partners need **alternating blocks of acidic and basic residues** in their
disordered regions. Shuffling which charged residues are acidic or basic
(keeping where the charges sit) abolished partitioning, and adding blocks
to other proteins conferred it. That is a pattern in the charge alphabet
(+ K/R, - D/E, 0 the rest) that need not be a sequence repeat.

`src/charge.rs` adds, per disordered region (at least 50 residues, at
least 10% charged):

- **Blocks** as Lyons et al. define them: every 10-residue window with net
  charge per residue at least 0.5 in magnitude (a net 5 of 10) is a block
  of that sign, and overlapping windows of the same sign merge. Their
  metric was the raw block count, which tracked partitioning best (r² 0.81
  over 12 regions).
- **Two nulls.** Raw block count rises with the fraction of charged
  residues, so the count is tested twice:
  - against full scrambles of the region (composition kept): are charges
    clustered into blocks beyond chance?
  - against their "charge scramble", signs shuffled among the charged
    positions: are acidic and basic blocks arranged non-randomly, by
    number of blocks and sign changes between neighbours, given where the
    charges are?
- **Periodic charge patterns**: the repeat periodogram run with a
  charge-product matrix (same sign +1, opposite -1, neutral 0), threshold
  from block shuffles. Regions not mostly covered by a sequence repeat or
  tract are "the charge pattern repeats, the sequence does not".

- **Adaptive scrambles, tail extrapolation, E-values and FDR.**
  - **Scrambles.** Each test starts with 200 scrambles and draws tenfold
    more, up to 1,000,000 (`--max-scrambles`), while fewer than 10 match
    or beat the region.
  - **Tail.** If fewer than 10 ever do, the p-value is extrapolated past
    the draws (`stats::geometric_tail`, see below) and marked
    "extrapolated".
  - **E-value.** E = p × the search space: the number of regions this
    extreme expected by chance. The search space is the regions tested in
    the run, or a fixed `-Z N` / `--search-space N` (HMMER's `-Z`;
    BLAST+'s `-dbsize`) so that runs of different sizes are on one scale.
  - **q-value.** Benjamini-Hochberg over the same search space (with
    `-Z`, as if the untested remainder had p = 1). Calls are made at q ≤
    0.05, separately for clustering and for the arrangement (the smaller
    of the two sign-shuffle p-values, doubled).

  The report shows p, E and q per region. `--tsv DIR` writes every
  tested region to `charge_patterns.tsv`.

**Choosing the tail estimator** (`cargo run --release --example
charge_tail`). Ten regions (the FDR calls, CTR9, SPT6, IWS1, NELFE,
MeCP2) were scrambled 2 million times per null to get the true tail. Each
estimator then predicted that tail from the first 20,000 draws. On the 55
points that lie past the 20,000-draw sample (where the truth still has at
least 10 draws):

| estimator | zero or undefined | below truth by >2x | log10(estimate/truth): median (range) |
|---|---|---|---|
| negative binomial (moment-matched) | 0 | 0 | +1.42 (+0.15 to +3.14) |
| generalised Pareto (Knijnenburg et al. 2009; jittered counts) | 10 | 11 | +0.29 (-4.23 to +2.00) |
| **geometric bound** | **0** | **0** | **+0.66 (-0.16 to +1.54)** |

- **The negative binomial is too heavy.** Block counts vary less than
  Poisson, so the fit falls back to a Poisson tail that is far too heavy.
- **The generalised Pareto is unsafe.** Fitted to integer counts, it
  sometimes infers a bounded tail and returns 0, e.g. SPT6's sign changes
  at a true 1.2e-3.
- **The geometric bound is the one used.** The survival function of a sum
  of independent indicators is log-concave, so the chord of log S from
  the median to the last well-sampled value is no steeper than the true
  tail beyond it. Extending it gives an upper bound: conservative, never
  zero, typically 4-5 times above the truth.

Being conservative costs power, so counting goes deep (1,000,000 draws)
and extrapolation covers only what is beyond that. At 100,000 draws
nothing on the ELM set was called. At D2P2 scale, where E ≤ 0.05 needs p
around 1e-8, extrapolation is the only route; `--max-scrambles` trades
time against tightness there.

Results are in a report section (with p, E and q), a `charge` track of +/-
blocks on the schematic and the architecture JSON.

**Lyons et al.'s proteins** (+ partitioned into MED1 condensates, -
did not):

| protein | region | charged | blocks (scrambles) | full scramble p | sign shuffle: blocks p / sign changes p |
|---|---|---|---|---|---|
| CTR9 (+) | 814-1173 | 0.46 | 10 (3.7) | 0.010 | 0.005 / 0.005 |
| SPT6 (+) | 1-366 | 0.48 | 14 (8.8) | 0.010 | 0.005 / 0.005 |
| PAF1 (+) | 249-531 | 0.43 | 8 (4.8) | 0.030 | 0.020 / 0.060 |
| LEO1 (+) | 478-666 | 0.45 | 5 (1.6) | 0.015 | 0.015 / 0.095 |
| MED1 | 1261-1581 | 0.28 | 3 (0.9) | 0.045 | 0.139 / 0.224 |
| IWS1 (+) | 1-568 | 0.44 | 10 (10.7) | 0.69 | 0.73 / 0.13 |
| LEO1 (+) | 1-453 | 0.43 | 10 (9.3) | 0.43 | 0.49 / 1.0 |
| CDK12 (+) | 1-544 | 0.34 | 6 (4.3) | 0.18 | 0.48 / 0.19 |
| negatives: FUS, NELFE, EWSR1, p300, MeCP2 | | | at most 4 | all > 0.05 | all > 0.05 |

What this shows:

- **CTR9 and SPT6 are clear.** These are the proteins Lyons et al.
  engineered with: far more blocks than composition gives, with acidic and
  basic blocks arranged non-randomly.
- **PAF1 and LEO1 are marginal**, and no negative region reaches p ≤ 0.05.
- **For IWS1 and LEO1's N-terminal regions the raw count is a composition
  effect.** They are so highly charged that scrambles give as many blocks.
  The block count conflates charge content with pattern, and the nulls
  separate them.
- **MED1's own region has few blocks** (at most 3), so the condensate
  scaffold is not itself blocky by this definition.

FoldIndex splits MED1's disordered region at 1247-1261. Imported disorder
scores would keep the region whole.

The table's p-values come from the first version (200 scrambles, before
FDR). With adaptive scrambles, CTR9 (clustering p 5e-4, sign changes
5e-5) and SPT6 (1.2e-3, 5e-5) are the two regions of the 40 in this panel
called at FDR 0.05.

On the 2,728 ELM proteins, 6,535 disordered regions are tested (3 min 15
s on 4 threads):

- **Charges clustered into blocks: 15 regions at FDR 0.05.** These
  include:
  - LRP1 3340-3790 (11 blocks against 3.5, all acidic; E 0.11);
  - CDCA2, NRG2, Sld2, Piccolo, TOP2A;
  - the Cav1.3 II-III loop in human and rat;
  - a juxtamembrane stretch of DCC in human, rat and mouse.
- **Individually significant regions: none.** No region reaches E ≤ 0.05.
  The best E-values are 0.11-0.17: suggestive individually, but as a set
  the list is about 95% real.
- **Acidic and basic blocks arranged non-randomly: none at FDR 0.05.**
  The best are a calicivirus protein, Piccolo and rat Cav1.3, all at q
  0.06. The arrangement test pays for being two tests (doubled) and for
  the conservative tail.

The first FDR version (counted p only, floor 1e-6) called 16 and 4. The
uncorrected p ≤ 0.01 counts (86 and 80) were mostly chance.

- **Periodic charge patterns**: 134 regions, 22 where the sequence does
  not repeat. These are called by the periodogram threshold (99.9th
  percentile of block-shuffle z), not by FDR.

Isoforms share an entry name, so their reports and files now carry the
isoform number (`A4_HUMAN-2`). Before this they overwrote each other's
JSON.

## Low-complexity tracts are not cassettes

The point of a cassette is a unit that motifs can repeat in, with the
exceptions embedded in it. Homopolymers and 2-3 residue degenerate repeats
have no such unit: a polyQ matches itself at every lag, and its clustered
residues beat the composition correction, so the periodogram reports it
(with flanks, since its windows reach past the tract). A region with period
2-3, or with one residue making up half of it, is therefore reported as a
**low-complexity tract** (e.g. `polyQ15 144-158`, `GP-rich24`), trimmed to
its main residues and shown on its own schematic track. It gets no
alignment, groups or subtypes. On the ELM proteins this removed 272 of
630 regions, mostly GP-rich, polyQ, polyP and polyA tracts, and left 358
cassettes. Of those, 82 have a motif periodic in the unit, and 62 of the 82
also carry exceptions (degenerate, unit-variant or one-off motifs).

## Minimal criterion: an ELM class in phase with the unit

Repeats are of interest as carriers of motifs. A repeat is an **ELM
cassette**, which gets the full analysis (motif table, cartoon, groups,
subtypes), only if it has at least two complete units (residues in at
least 70% of the columns) and at least one ELM class in phase with the
unit (periodic, degenerate or unit variant).

Every other repeat found outside folded domains is still reported, as a
**plain repeat** (`r1`, `r2`, ...). It gets one line with its period, unit
count and consensus, an `r` on the schematic, a dashed outline in the plot
and the class `plain repeat` in the TSV and JSON. Plain repeats stay out of
groups and subtypes, and motif clusters say when they contain one ("landing
strip containing plain repeat r2"). `--all-repeats` gives plain repeats the
full analysis. The looser rule tried first, "ELM sites beyond chance", let
in spurious cassettes, because a single match of a rare class is "beyond
chance" on its own (Phactr1's residues 1-16, one full unit with five
one-off rare-class matches, is now plain repeat r1).

**Phase in short cassettes.** A Rayleigh test can't reach significance
with 3-4 sites even when they share a column, so it missed Phactr1's RPEL
motifs (3 of 3 units, column 10, R = 1.00, p = 0.1). Phase is now also
tested exactly. Take the most units whose site falls in one window of the
unit (±1 column, or the same column for periods under 10). Its p-value is
the binomial tail of that count with window width/period per unit, times
the number of windows. For the RPEL triple that's 38 × (3/38)³ = 0.019, so
LIG_Actin_RPEL_3 is periodic. The smaller of the two p-values is used.

On the ELM proteins this gives **110 ELM cassettes in 88 proteins**,
alongside 248 plain repeats, 206 structured repeats and 272 low-complexity
tracts. 121 plain repeats lie inside an ELM landing strip. Eps15R is one
example: its DPF repeat (`DPFQNDPPFKS`, 3 units) has too few units for any
phase test, but sits in a 21-site AP2 strip. The
commonest periodic classes are LIG_SH3_3 (17 cassettes), DOC_WW_Pin1_4
(14), LIG_FHA_2 (12), MOD_ProDKin_1 and LIG_WD40_WDR5_VDV_2 (11 each).
Interleaved groups remain in SRRM2 (A B A) and a *P. falciparum* protein
(Q8I492, A B C D C A A). 10 cassettes have interleaved unit subtypes,
including titin's PEVK cassettes, IWS1 and CCDC8. Nsp1's NxFG repeat,
Pan1's TQPVQP repeat and Eps15R's DPF repeat are reported as plain repeats.

## Several cassettes in one protein: the architecture view

Proteins often carry more than one cassette, of one unit or several,
interleaved along the sequence. Three additions describe this:

- **Groups** (`cassettes::profile_similarity`). Cassettes within one protein
  that share a unit form a *group*; "family" is kept for relationships
  between proteins. Each aligned cassette
  keeps its unit profile (residue frequencies per column). Two cassettes
  with periods within 25% are compared column by column at the best
  rotation of one unit against the other: the mean expected EDSSMat62 score
  between matched columns, less the score expected between background
  residues, scaled by each profile's score against itself (about 1 for the
  same unit, 0 for unrelated ones). At 0.5 or more they are one group.
  Groups get letters in order of appearance and cassettes are labelled
  A1, B1, A2, ...
- **Unit subtypes** (`cassettes::unit_types`). A cassette's units are
  clustered into 2 or 3 subtypes (k-medoids on the fraction of identical
  residues in shared aligned columns, best mean silhouette). Partial units,
  filling under 70% of the columns and usually at the ends, are left out
  (`.` in the pattern). The null shuffles residues among units within each
  column: every column keeps its composition, so the profile is unchanged,
  but residues that vary together across columns (which is what subtypes
  are) are broken up. Subtypes count at p ≤ 0.01 (100 shuffles), and the
  order of the units is then read as follows:
  - **regular** (abab, abcabc): the cassette is *grown* to the longer unit
    and realigned, and reported as a composite (`p14 = 2x7 ab`), so the
    unit described is the one that carries the variation;
  - **irregular, in blocks** (aaaabbbbcccc: about one run per subtype):
    adjacent sub-cassettes, e.g. huntingtin's polyQ then polyP;
  - **irregular, interleaved** (aaababaabb): subtypes mixed through the
    cassette. These are drawn as their own track and their subtypes are
    compared with the protein's *other* groups: "B1 subtype a resembles
    A1" says that a kind of unit from one cassette also turns up inside
    another.
- **Composite units already found by the periodogram**
  (`cassettes::sub_units`). Growing from p to 2p needs evidence, because a
  repeat of p is just as periodic at 2p, 3p, ... (preferring the longest
  harmonic gave CTD period 63 and Nsp1 114). When the periodogram has
  already chosen the longer unit (alternating subtypes of 7 found as period
  14), the cassette is realigned at half and a third of its period and the
  sub-units are tested for alternating subtypes that are also alike beyond
  their composition. Without that second condition, any unit cut in half
  would "alternate".

The report starts each protein with an end-to-end schematic, one column per
`length/100` residues:

    Architecture (1 column = 4.6 aa):
      residue   |1        |47       |93       |139      |186      |232      |278      |325 ...
      disorder  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ...
      cassettes .................AAAAAAAAAAAA....BBBBBBBBBBBBBBBB....AAAAAAAAA......BBBBBBBBBB ...
      LIG_AP2al ..................................*-**-*----*-*------------------------*-*-**-* ...
      LIG_Arc_N ..................***-*****............................................... ...
      N -79- [A1 80-132 p7x8] -21- [B1 154-223 p11x7] -25- [A2 249-287 p7x7] -29- [B2 317-377 p11x6] -86- C
      Group A: A1 (80-132), A2 (249-287); period 7/7; unit similarity 0.93-0.93
      Group B: B1 (154-223), B2 (317-377); period 11/11; unit similarity 0.95-0.95
      Order: A B A B (interleaved groups)

The tracks are disorder (`~` disordered, `=` ordered), cassettes by group
letter (`#` a structured repeat, not analysed), unit subtypes (`a`/`b`/`c`,
for mixed and composite cassettes), coiled coils (`h`), and the
strongest cluster of up to six ELM classes (`*` site, `-` cluster span).
Next comes a linear summary of cassettes and linker lengths, with composite
units marked (`p14x7 = 2x7 ab`). The group listing gives members and
similarities, and the order line classifies the arrangement: one group in
separate blocks, distinct groups in sequence, or interleaved groups (a
group recurs after another's cassette). With `--json DIR`, each protein
also gets `NAME_architecture.json` (disorder per residue, cassettes with
units, groups, composites, coiled coils, top clusters and their sites),
and `dev/plot-cassette.py` draws it as a figure (`--region START-END` to
zoom), with subtype b and c units in lighter shades.

Synthetic tests (`ostinato --threshold 4.8`, 10% substitutions, random
disordered-like filler):

| protein | built as | found |
|---|---|---|
| SYN1 | A(7) B(11) A B with linkers | A1 B1 A2 B2, interleaved |
| SYN2 | A B C(9) adjacent, no linkers | A1 B1 C1, distinct in sequence |
| SYN3 | (A B) x 8, alternating units | one cassette of period 18 |
| SYN4 | A B A adjacent, far A | A1 B1 A2 A3, interleaved |
| SYN5 | (YSPTSPS YKPEKPE) x 6 | period 14, composite 2x7 ab |
| SYN6 | YSPTSPS/YKPEKPE units as aaababaabbabba | period 7, interleaved subtypes, order recovered (shifted one unit by a partial end unit) |
| SYN7 | A(7)/B(11) units as aaababaabbabba | partly: one period 18 cassette over part of it |

SYN3 shows one limit: unrelated alternating units (A is not a variant of
B) are just a longer unit, and you can't tell otherwise from the sequence
alone. SYN7 shows another: units of different lengths mixed irregularly
have no single period, so the periodogram sees only fragments. Aligning
units of more than one profile (one profile per group) would be the way to
handle it.

On the 2,728 ELM instance proteins (1 min 50 s on 4 threads), 113 have more
than one aligned cassette: 98 with distinct groups in sequence, 10 with
one group in separate blocks, and 5 with interleaved groups. Some
examples:

- **SRRM2**: A A B B A C C D. Its SR/SP-rich group A cassettes
  (periods 9-12) flank two 19-residue B cassettes, and every cassette sits
  inside CDK, PKB and proline-directed kinase landing strips. B1 and B2 mix
  three unit subtypes.
- **Titin PEVK region** (10158-11686): four cassettes of 28-residue PEVK modules (consensus VVPKKPEVPPPKVPEVPKEVVPEKKVPV)
  (C, similarity 0.76-0.89) with a 7-residue cassette (D) between the third
  and fourth. C1 and C4 have interleaved subtypes (aaabaabbaa), across SH3
  and TRAF3 site strips.
- **Interleaved subtypes** turned up in 22 cassettes, for example p57Kip2's
  PAPA region (AP and VA units), IWS1, EBNA1, ataxin-2, PacC and nucleolin.
  A further 21 cassettes had subtypes in blocks, such as huntingtin's
  N-terminus (the N17 helix, then polyQ, then polyP: three subtypes in three
  runs).

Very short periods (2-3) give coarse subtypes: a unit is just a residue
pair.

## Next steps

- **A stronger disorder predictor** as default (or documented imports from
  AIUPred/metapredict/AlphaFold), replacing the FoldIndex plus complexity
  heuristic.
- **Coiled coils**: a proper coiled-coil predictor (position-specific
  scoring, as in COILS/MARCOIL) instead of the a/d hydrophobicity heuristic,
  and statistics for whether modification sites prefer particular heptad
  positions.
- **Consensus motif discovery** in cassettes without ELM enrichment.
- **Benchmark** on ELM proteins with several true positive instances of a
  class (154 proteins; excluding extracellular glycosylation sites), plus
  known repeat proteins.
