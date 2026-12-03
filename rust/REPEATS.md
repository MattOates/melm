# Repeat detection (prototype)

Finding repeat structure in disordered regions, as a first step towards
classifying ELM matches as periodic (repeated in every unit, a "landing
strip"), degenerate (missing from some units) or unit-specific (one-off,
often more complex functional motifs). This prototype covers the first
step: where are the repeats, and what is their period?

    cargo build --release
    ./target/release/melm-repeats PROTEINS.fasta [--matrix edssmat62|identity] [--out-dir DIR]

## Method (`src/repeats.rs`)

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
- **Regions.** Runs above threshold, given their most common period, then
  trimmed to where that period itself is significant (long-lag windows
  otherwise "see" a repeat from outside it), spanning at least 1.5 periods.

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

## Motif-level clustering (`src/clusters.rs`, `melm-clusters`)

Landing strips are repeats of a *motif*, not of the sequence, so this looks
at where matches of one ELM class fall. Overlapping matches are merged into
sites; every run of consecutive sites (spanning at most 1,500 residues) is
scored by the Poisson tail of its sites against the class's expected match
count over the span (exact per-position probabilities under the protein's
composition, from `stats.rs`), keeping the best run; that best score is
calibrated against 49 whole-protein and 49 block shuffles.

    ./target/release/melm-clusters PROTEINS.fasta [--library LIB.json] [--benchmark]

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

## Next steps

- **Join the two analyses** into one report per protein: phase coherence,
  overlap, spacing against period and co-clustering, as above.
- **Units and alignment for cassette regions:** wraparound dynamic
  programming against a profile of the detected period, to cut regions into
  units of varying length and align them.
- **Classify ELM matches** against the unit alignment (periodic, degenerate,
  unit-specific), with occupancy, spacing and significance under the
  region's composition.
- **Benchmark** on ELM proteins with several true positive instances of a
  class (154 proteins; excluding extracellular glycosylation sites), plus
  known repeat proteins.
