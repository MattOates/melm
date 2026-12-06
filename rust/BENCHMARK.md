# Benchmarking ELM match statistics

melm only sees a sequence: no orthologues, structure or proteome. This
benchmark asks which statistics, computed from the sequence alone, best
separate real ELM instances from the rest of what melm reports.

Run it with `dev/benchmark-stats.sh` (it builds `ostinato` and runs
`ostinato bench stats`, and
downloads ELM's instance proteins if you don't pass a FASTA).

## Method

- **Data:** the bundled ELM library (`.elm.json`, ELM download of
  2026-12-01) and the sequences of the 2,728 proteins ELM annotates
  instances in.
- **Candidates:** every match of every class in those proteins, as melm
  reports them (905,412 matches).
- **Labels:** a match is *positive* if it overlaps a true positive instance
  of the same class in that protein (4,850 matches), *negative* if it
  overlaps none (or only false positive / true negative instances), and left
  out if it overlaps an instance of unknown logic. Unannotated matches
  aren't necessarily false, so absolute numbers are pessimistic; what
  matters is how the scores compare.
- **Pooled:** ROC AUC and average precision (AP) over all labelled matches:
  how well a score ranks real instances above everything else melm reports.
  AP's chance baseline is the positive fraction, 0.005.
- **Within class:** the mean ROC AUC over the 170 classes with both
  positives and negatives, using only matches of the class in proteins with
  a true positive of it: does a score add anything beyond which class
  matched?

## Scores

| score | what it is |
|---|---|
| `current_prob` | melm's existing probability (`-P`): product of the matched residues' background frequencies |
| `entropy_rate` | melm's existing complexity rate (`-C`) |
| `elm_class_prob` | ELM's published per-class probability |
| `p_global` | exact probability that the class's pattern matches at this position, under melm's global background, computed over the pattern's DFA |
| `E_global` | expected number of chance matches of the class in a sequence this long (sum of `p_global` over positions) |
| `p_seq`, `E_seq` | the same under the sequence's own composition (smoothed with 20 pseudo-residues of the global background) |
| `p_window`, `E_window` | the same under the composition of ±30 residues around the match; `E_window` is expected matches in a stretch that long |
| `shuffle_p` | fraction of 99 composition-preserving shuffles of the ±30 window in which the class still matches |
| `complexity` | Wootton-Federhen complexity (as in SEG) of the ±30 window |

## Results

| score | pooled AUC | pooled AP | within-class AUC |
|---|---|---|---|
| `current_prob` | 0.574 | 0.014 | 0.477 |
| `entropy_rate` | 0.484 | 0.005 | 0.532 |
| `elm_class_prob` | 0.832 | 0.113 | 0.500 |
| `p_global` | 0.804 | 0.096 | 0.505 |
| `E_global` | 0.861 | 0.134 | 0.626 |
| `p_seq` | 0.804 | 0.114 | 0.570 |
| **`E_seq`** | **0.863** | **0.158** | **0.638** |
| `p_window` | 0.791 | 0.118 | 0.564 |
| `E_window` | 0.826 | 0.136 | 0.570 |
| `shuffle_p` | 0.811 | 0.032 | 0.568 |
| `complexity` | 0.358 | 0.004 | 0.421 |

Window size barely matters: ±15 and ±50 give `E_window` AUCs of 0.821 and
0.830, and `shuffle_p` 0.794 and 0.821.

## What it shows

- **melm's existing scores don't work.** `current_prob` is close to chance
  overall and slightly worse than chance within a class: it scores the exact
  matched string, so long matches through permissive gaps look "rare". The
  entropy rate is at chance.
- **Expected counts are the best score.** `E_seq`, the expected number of
  chance matches of the class in this sequence given its own composition,
  ranks real instances best on every measure: 11x the average precision of
  `current_prob`. It combines how permissive the pattern is, how long the
  sequence is, and how biased its composition is.
- **Whole-sequence composition beats local windows.** Windowed backgrounds
  and shuffles help a little within a class but are noisier overall;
  `shuffle_p` with 99 shuffles is also too coarse (many ties) for good
  average precision.
- **Real motifs sit in low-complexity sequence.** `complexity` is strongly
  *inverted* (AUC 0.36, i.e. 0.64 the other way round): instances are in
  low-complexity, typically disordered, regions. A SEG-style low-complexity
  filter would remove real motifs. Adding low complexity to `E_seq` as a
  disorder proxy helps only a little (fitted on half the classes, tested on
  the other half: AUC 0.852 to 0.857, AP 0.172 to 0.177), which suggests a
  real disorder predictor is the bigger next win.
- **Exact pattern probabilities agree with ELM's.** Across classes,
  `p_global` correlates with ELM's published probability (r = 0.85 on log
  scale, identical median). The exceptions are patterns anchored with `^`
  or `$`, which ELM appears to average over a typical protein length (~560
  residues); `p_global` is the probability at the terminus itself, and
  `E_global`/`E_seq` then treat anchored and unanchored classes
  consistently.

## Caveats

- Unannotated matches are treated as negatives; some are real motifs.
- `E_global`'s within-class gain comes only from sequence length (longer
  proteins have more chance matches), which is real multiple testing but
  also reflects which proteins ELM annotates.
- Several overlapping matches can cover one instance; each counts.
