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

## Next steps

- **Motif-level clustering, complementary to this:** for each ELM class,
  is the number of matches in a window more than its composition-corrected
  expectation (from `stats.rs`, a Poisson tail), and are they more regularly
  spaced than chance? That targets landing strips directly, whatever the
  spacer sequence.
- **Units and alignment for cassette regions:** wraparound dynamic
  programming against a profile of the detected period, to cut regions into
  units of varying length and align them.
- **Classify ELM matches** against the unit alignment (periodic, degenerate,
  unit-specific), with occupancy, spacing and significance under the
  region's composition.
- **Benchmark** on ELM proteins with several true positive instances of a
  class (154 proteins; excluding extracellular glycosylation sites), plus
  known repeat proteins.
