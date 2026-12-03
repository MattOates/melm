//! Benchmark of ELM match scores against ELM's annotated instances.
//!
//!   melm-benchmark LIBRARY.json INSTANCE_PROTEINS.fasta [--window N]
//!                  [--shuffles N] [--out matches.tsv]
//!
//! Every match of every ELM class in the proteins ELM annotates instances
//! in is scored several ways and labelled: positive if it overlaps a true
//! positive instance of the same class, negative if it overlaps no instance
//! of the class (or only false positive / true negative ones), and left out
//! if it overlaps an instance of unknown logic. Unannotated matches aren't
//! necessarily false, so absolute numbers are pessimistic; the comparison
//! between scores is what matters.
//!
//! Reports, for each score, the pooled ROC AUC and average precision over
//! all matches, and the mean within-class AUC over matches of a class in the
//! proteins with a true positive instance of that class.

use melm::assign::{Assigner, Filters, Regions};
use melm::fasta;
use melm::library::Library;
use melm::stats::{self, Composition, PatternModel, Rng};
use std::collections::HashMap;
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// Each score, named, with "higher means more likely real"
const SCORES: &[&str] = &[
    "current_prob",
    "entropy_rate",
    "elm_class_prob",
    "p_global",
    "E_global",
    "p_seq",
    "E_seq",
    "p_window",
    "E_window",
    "shuffle_p",
    "complexity",
];

/// An annotated instance: start, end (1-based, inclusive) and logic
type Annotated = (usize, usize, String);

#[derive(Clone, Copy, PartialEq)]
enum Label {
    Positive,
    Negative,
    Unknown,
}

struct Row {
    protein: String,
    class: String,
    start: usize,
    end: usize,
    seq: String,
    label: Label,
    class_has_tp_here: bool,
    values: Vec<f64>, // raw values, in SCORES order
}

fn neglog(p: f64) -> f64 {
    -(p.max(1e-300)).log10()
}

/// Turn raw values into "higher is more likely real" scores
fn score(name: &str, value: f64) -> f64 {
    match name {
        "entropy_rate" | "complexity" => value,
        _ => neglog(value),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut positional = Vec::new();
    let (mut window, mut shuffles, mut out) = (30usize, 99u32, None);
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--window" => {
                window = args[i + 1].parse().expect("--window N");
                i += 1;
            }
            "--shuffles" => {
                shuffles = args[i + 1].parse().expect("--shuffles N");
                i += 1;
            }
            "--out" => {
                out = Some(args[i + 1].clone());
                i += 1;
            }
            other => positional.push(other.to_string()),
        }
        i += 1;
    }
    let [library_path, proteins_path] = &positional[..] else {
        eprintln!("usage: melm-benchmark LIBRARY.json PROTEINS.fasta [--window N] [--shuffles N] [--out FILE]");
        std::process::exit(2);
    };

    let library = Library::load(std::path::Path::new(library_path))
        .expect("library")
        .expect("library exists");
    let records = fasta::read(proteins_path).expect("proteins");
    let accession = |id: &str| id.split('|').nth(1).unwrap_or(id).to_string();

    // Instances by (protein accession, class): (start, end, logic)
    let mut instances: HashMap<(String, String), Vec<Annotated>> = HashMap::new();
    for (name, class) in &library.elms {
        for inst in &class.instances {
            if let (Ok(s), Ok(e)) = (inst.start.parse(), inst.end.parse()) {
                instances
                    .entry((inst.id.clone(), name.clone()))
                    .or_default()
                    .push((s, e, inst.logic.clone()));
            }
        }
    }

    let assigner = Assigner::new(&library, Filters::default());
    let global = stats::global_composition();
    let models: HashMap<&str, PatternModel> = library
        .elms
        .iter()
        .filter_map(|(n, c)| Some((n.as_str(), PatternModel::new(c.regex.as_deref()?).ok()?)))
        .collect();
    // Global position probabilities per class (first residue, elsewhere)
    let global_probs: HashMap<&str, _> = {
        let started = std::time::Instant::now();
        let probs = models
            .iter()
            .map(|(n, m)| {
                let mut c = m.cache();
                (
                    *n,
                    (
                        m.position_probabilities(&mut c, &global, true),
                        m.position_probabilities(&mut c, &global, false),
                    ),
                )
            })
            .collect();
        eprintln!(
            "Global pattern probabilities for {} classes in {:.2?}",
            models.len(),
            started.elapsed()
        );
        probs
    };

    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let next = AtomicUsize::new(0);
    let rows = Mutex::new(Vec::new());
    let started = std::time::Instant::now();
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let mut caches = assigner.caches();
                let mut model_caches: HashMap<&str, stats::ModelCache> =
                    models.iter().map(|(n, m)| (*n, m.cache())).collect();
                let mut local = Vec::new();
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(record) = records.get(i) else { break };
                    let acc = accession(&record.id);
                    let seq = record.sequence.as_bytes();
                    let len = seq.len();
                    let seq_comp = stats::composition(seq, &global, 20.0);
                    let mut seq_probs: HashMap<String, _> = HashMap::new();
                    for a in assigner.assign(&mut caches, &record.sequence, &Regions::default()) {
                        let class = library.elms.get(&a.elm).unwrap();
                        let model = &models[a.elm.as_str()];
                        let mc = model_caches.get_mut(a.elm.as_str()).unwrap();
                        let (start0, end0) = (a.start - 1, a.end);
                        let at_start = start0 == 0;
                        let remaining = len - start0;

                        let (gf, gr) = &global_probs[a.elm.as_str()];
                        let p_global = if at_start { gf } else { gr }.with_remaining(remaining);
                        let e_global = stats::expected_matches(gf, gr, len);

                        let (sf, sr) = seq_probs.entry(a.elm.clone()).or_insert_with(|| {
                            (
                                model.position_probabilities(mc, &seq_comp, true),
                                model.position_probabilities(mc, &seq_comp, false),
                            )
                        });
                        let p_seq = if at_start { &*sf } else { &*sr }.with_remaining(remaining);
                        let e_seq = stats::expected_matches(sf, sr, len);

                        let ws = start0.saturating_sub(window);
                        let we = (end0 + window).min(len);
                        let win_comp: Composition = stats::composition(&seq[ws..we], &global, 20.0);
                        let wf = model.position_probabilities(mc, &win_comp, ws == 0);
                        let wr = model.position_probabilities(mc, &win_comp, false);
                        let p_window = if at_start { &wf } else { &wr }.with_remaining(remaining);
                        // Expected matches in a window-sized stretch of this composition
                        let e_window = stats::expected_matches(&wf, &wr, we - ws);

                        let seed = acc
                            .bytes()
                            .chain(a.elm.bytes())
                            .fold(a.start as u64, |h, b| {
                                h.wrapping_mul(31).wrapping_add(b as u64)
                            });
                        let shuffle_p =
                            model.shuffle_pvalue(mc, seq, ws..we, shuffles, &mut Rng::new(seed));

                        let elm_class_prob = class
                            .probability
                            .as_deref()
                            .and_then(|p| p.parse().ok())
                            .unwrap_or(1.0);
                        let complexity = stats::complexity(&seq[ws..we]);

                        let annotated = instances.get(&(acc.clone(), a.elm.clone()));
                        let overlapping: Vec<&String> = annotated
                            .into_iter()
                            .flatten()
                            .filter(|(s, e, _)| a.start <= *e && *s <= a.end)
                            .map(|(_, _, l)| l)
                            .collect();
                        let label = if overlapping.iter().any(|l| *l == "TP") {
                            Label::Positive
                        } else if overlapping.iter().any(|l| *l == "U") {
                            Label::Unknown
                        } else {
                            Label::Negative
                        };
                        let class_has_tp_here =
                            annotated.is_some_and(|v| v.iter().any(|(_, _, l)| l == "TP"));
                        local.push(Row {
                            protein: acc.clone(),
                            class: a.elm.clone(),
                            start: a.start,
                            end: a.end,
                            seq: a.seq.clone(),
                            label,
                            class_has_tp_here,
                            values: vec![
                                a.prob,
                                a.entropy_rate,
                                elm_class_prob,
                                p_global,
                                e_global,
                                p_seq,
                                e_seq,
                                p_window,
                                e_window,
                                shuffle_p,
                                complexity,
                            ],
                        });
                    }
                }
                rows.lock().unwrap().extend(local);
            });
        }
    });
    let mut rows = rows.into_inner().unwrap();
    rows.sort_by(|a, b| (&a.protein, &a.class, a.start).cmp(&(&b.protein, &b.class, b.start)));
    eprintln!(
        "Scored {} matches in {} proteins in {:.2?} on {threads} threads",
        rows.len(),
        records.len(),
        started.elapsed()
    );

    if let Some(path) = out {
        let mut f = std::io::BufWriter::new(std::fs::File::create(&path).expect("out"));
        writeln!(
            f,
            "protein\tclass\tstart\tend\tseq\tlabel\tclass_has_tp_here\t{}",
            SCORES.join("\t")
        )
        .unwrap();
        for r in &rows {
            let label = match r.label {
                Label::Positive => "TP",
                Label::Negative => "neg",
                Label::Unknown => "unknown",
            };
            let values: Vec<String> = r.values.iter().map(|v| format!("{v:.6e}")).collect();
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{}\t{label}\t{}\t{}",
                r.protein,
                r.class,
                r.start,
                r.end,
                r.seq,
                r.class_has_tp_here as u8,
                values.join("\t")
            )
            .unwrap();
        }
    }

    let labelled: Vec<&Row> = rows.iter().filter(|r| r.label != Label::Unknown).collect();
    let positives = labelled
        .iter()
        .filter(|r| r.label == Label::Positive)
        .count();
    println!(
        "{} labelled matches: {positives} positive, {} negative (window ±{window}, {shuffles} shuffles)\n",
        labelled.len(),
        labelled.len() - positives
    );
    println!(
        "{:<15} {:>11} {:>11} {:>16} {:>8}",
        "score", "pooled AUC", "pooled AP", "within-class AUC", "classes"
    );
    for (k, name) in SCORES.iter().enumerate() {
        let scored: Vec<(f64, bool)> = labelled
            .iter()
            .map(|r| (score(name, r.values[k]), r.label == Label::Positive))
            .collect();
        let (auc, ap) = (roc_auc(&scored), average_precision(&scored));
        // Within class: matches of the class in proteins with a TP of it
        let mut by_class: HashMap<&str, Vec<(f64, bool)>> = HashMap::new();
        for r in labelled.iter().filter(|r| r.class_has_tp_here) {
            by_class
                .entry(&r.class)
                .or_default()
                .push((score(name, r.values[k]), r.label == Label::Positive));
        }
        let aucs: Vec<f64> = by_class
            .values()
            .filter(|v| v.iter().any(|x| x.1) && v.iter().any(|x| !x.1))
            .map(|v| roc_auc(v))
            .collect();
        let within = aucs.iter().sum::<f64>() / aucs.len().max(1) as f64;
        println!(
            "{name:<15} {auc:>11.3} {ap:>11.4} {within:>16.3} {:>8}",
            aucs.len()
        );
    }
    println!(
        "\n(AUC 0.5 = no better than chance; AP baseline = positive fraction {:.4})",
        positives as f64 / labelled.len().max(1) as f64
    );
}

/// ROC AUC (Mann-Whitney U with average ranks for ties)
fn roc_auc(scored: &[(f64, bool)]) -> f64 {
    let mut v: Vec<&(f64, bool)> = scored.iter().collect();
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let (mut rank_sum, mut i) = (0.0, 0);
    while i < v.len() {
        let mut j = i;
        while j < v.len() && v[j].0 == v[i].0 {
            j += 1;
        }
        let avg = (i + j + 1) as f64 / 2.0; // ranks are 1-based
        rank_sum += avg * v[i..j].iter().filter(|x| x.1).count() as f64;
        i = j;
    }
    let pos = v.iter().filter(|x| x.1).count() as f64;
    let neg = v.len() as f64 - pos;
    if pos == 0.0 || neg == 0.0 {
        return f64::NAN;
    }
    (rank_sum - pos * (pos + 1.0) / 2.0) / (pos * neg)
}

/// Average precision, ties broken pessimistically (negatives first)
fn average_precision(scored: &[(f64, bool)]) -> f64 {
    let mut v: Vec<&(f64, bool)> = scored.iter().collect();
    v.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
    let total = v.iter().filter(|x| x.1).count() as f64;
    let (mut hits, mut ap) = (0.0, 0.0);
    for (k, x) in v.iter().enumerate() {
        if x.1 {
            hits += 1.0;
            ap += hits / (k + 1) as f64;
        }
    }
    if total == 0.0 {
        f64::NAN
    } else {
        ap / total
    }
}
