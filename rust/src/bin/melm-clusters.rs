//! Prototype: find clusters of the same ELM class ("landing strips").
//!
//!   melm-clusters PROTEINS.fasta [--library LIBRARY.json] [--shuffles N]
//!                 [--min-sites N] [--report-p P] [--benchmark]
//!
//! For each protein and ELM class with at least --min-sites sites (merged
//! overlapping matches), finds the most surprising run of sites against the
//! class's expected match rate under the protein's composition (see
//! melm::clusters), then calibrates it against shuffled copies of the
//! protein:
//!   p_whole: shuffling the whole protein (keeps its overall composition)
//!   p_block: shuffling within blocks of 40 (keeps local composition too)
//! Each p is (1 + shuffles scoring at least as high) / (1 + shuffles).
//!
//! With --benchmark, (protein, class) pairs are labelled from the library's
//! instances: positive with at least 3 true positive instances of the class
//! in the protein, negative with none (1-2 are left out), and each score's
//! ROC AUC and average precision are reported.

use melm::assign::{Assigner, Filters, Regions};
use melm::clusters::{best_cluster, sites, Cluster, Site};
use melm::fasta;
use melm::library::{default_library_path, Library};
use melm::repeats::block_shuffle;
use melm::stats::{self, PatternModel, Rng};
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// A named way of scoring a (protein, class) pair
type ScoreFn = fn(&Found) -> f64;

const BLOCK: usize = 40;
/// Longest span considered for a cluster
const MAX_SPAN: usize = 1500;

struct Found {
    protein: String,
    name: String,
    class: String,
    cluster: Cluster,
    sites: Vec<Site>,
    total_sites: usize,
    total_expected: f64,
    p_whole: f64,
    p_block: f64,
    sequence_of_sites: Vec<String>,
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (mut library_path, mut shuffles, mut min_sites, mut report_p, mut benchmark, mut input) =
        (default_library_path(), 49u32, 3usize, 0.02f64, false, None);
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--library" => {
                library_path = args[i + 1].clone().into();
                i += 1;
            }
            "--shuffles" => {
                shuffles = args[i + 1].parse().expect("--shuffles N");
                i += 1;
            }
            "--min-sites" => {
                min_sites = args[i + 1].parse().expect("--min-sites N");
                i += 1;
            }
            "--report-p" => {
                report_p = args[i + 1].parse().expect("--report-p P");
                i += 1;
            }
            "--benchmark" => benchmark = true,
            other => input = Some(other.to_string()),
        }
        i += 1;
    }
    let Some(input) = input else {
        eprintln!("usage: melm-clusters PROTEINS.fasta [--library FILE] [--shuffles N] [--min-sites N] [--report-p P] [--benchmark]");
        std::process::exit(2);
    };
    let library = Library::load(&library_path)
        .expect("library")
        .expect("library exists");
    let records = fasta::read(&input).expect("proteins");
    let assigner = Assigner::new(&library, Filters::default());
    let models: HashMap<&str, PatternModel> = library
        .elms
        .iter()
        .filter_map(|(n, c)| Some((n.as_str(), PatternModel::new(c.regex.as_deref()?).ok()?)))
        .collect();
    let global = stats::global_composition();

    let started = std::time::Instant::now();
    let next = AtomicUsize::new(0);
    let found = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let mut caches = assigner.caches();
                let mut model_caches: HashMap<String, stats::ModelCache> = HashMap::new();
                let mut local = Vec::new();
                loop {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    let Some(record) = records.get(k) else { break };
                    let seq = record.sequence.as_bytes();
                    let len = seq.len();
                    if len == 0 {
                        continue;
                    }
                    let composition = stats::composition(seq, &global, 20.0);
                    // Running sums of each class's per-position probability; the
                    // shuffles keep the composition, so these serve them too
                    let mut cumulative: HashMap<String, std::rc::Rc<Vec<f64>>> = HashMap::new();
                    let mut cumulative_for = |class: &str,
                                              cache: &mut HashMap<String, stats::ModelCache>|
                     -> std::rc::Rc<Vec<f64>> {
                        cumulative
                            .entry(class.to_string())
                            .or_insert_with(|| {
                                let model = &models[class];
                                let mc = cache
                                    .entry(class.to_string())
                                    .or_insert_with(|| model.cache());
                                let first = model.position_probabilities(mc, &composition, true);
                                let rest = model.position_probabilities(mc, &composition, false);
                                let mut c = Vec::with_capacity(len + 1);
                                c.push(0.0);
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
                    let mut analyse =
                        |s: &[u8],
                         cache: &mut HashMap<String, stats::ModelCache>|
                         -> HashMap<String, (Cluster, Vec<Site>, f64)> {
                            let text = String::from_utf8_lossy(s);
                            let mut by_class: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
                            for a in assigner.assign(&mut caches, &text, &Regions::default()) {
                                by_class.entry(a.elm).or_default().push((a.start, a.end));
                            }
                            let mut out = HashMap::new();
                            for (class, matches) in by_class {
                                let class_sites = sites(&matches);
                                if class_sites.len() < min_sites {
                                    continue;
                                }
                                let c = cumulative_for(&class, cache);
                                if let Some(cluster) =
                                    best_cluster(&class_sites, &c, min_sites, MAX_SPAN)
                                {
                                    out.insert(class, (cluster, class_sites, c[len]));
                                }
                            }
                            out
                        };
                    let observed = analyse(seq, &mut model_caches);
                    if observed.is_empty() {
                        continue;
                    }
                    let mut beaten_whole: HashMap<&str, u32> = HashMap::new();
                    let mut beaten_block: HashMap<&str, u32> = HashMap::new();
                    let mut rng = Rng::new(k as u64 * 1_000_003 + 17);
                    for _ in 0..shuffles {
                        let mut whole = seq.to_vec();
                        rng.shuffle(&mut whole);
                        let shuffled = analyse(&whole, &mut model_caches);
                        let blocked =
                            analyse(&block_shuffle(seq, BLOCK, &mut rng), &mut model_caches);
                        for (class, (cluster, _, _)) in &observed {
                            if shuffled
                                .get(class)
                                .is_some_and(|s| s.0.score >= cluster.score)
                            {
                                *beaten_whole.entry(class).or_default() += 1;
                            }
                            if blocked
                                .get(class)
                                .is_some_and(|s| s.0.score >= cluster.score)
                            {
                                *beaten_block.entry(class).or_default() += 1;
                            }
                        }
                    }
                    let p =
                        |n: Option<&u32>| (1.0 + *n.unwrap_or(&0) as f64) / (1.0 + shuffles as f64);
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
                    for (class, (cluster, class_sites, total_expected)) in &observed {
                        let sequence_of_sites = class_sites[cluster.first..=cluster.last]
                            .iter()
                            .map(|s| {
                                format!("{}:{}", s.start, &record.sequence[s.start - 1..s.end])
                            })
                            .collect();
                        local.push(Found {
                            protein: accession.clone(),
                            name: name.clone(),
                            class: class.clone(),
                            cluster: cluster.clone(),
                            sites: class_sites.clone(),
                            total_sites: class_sites.len(),
                            total_expected: *total_expected,
                            p_whole: p(beaten_whole.get(class.as_str())),
                            p_block: p(beaten_block.get(class.as_str())),
                            sequence_of_sites,
                        });
                    }
                }
                found.lock().unwrap().extend(local);
            });
        }
    });
    let mut found = found.into_inner().unwrap();
    found.sort_by(|a, b| {
        (&a.name, -a.cluster.score)
            .partial_cmp(&(&b.name, -b.cluster.score))
            .unwrap()
    });
    eprintln!(
        "{} (protein, class) pairs with ≥{min_sites} sites in {} proteins, {shuffles}+{shuffles} shuffles each, in {:.1?}",
        found.len(),
        records.len(),
        started.elapsed()
    );

    if benchmark {
        run_benchmark(&library, &found);
        return;
    }
    let mut current = String::new();
    for f in found
        .iter()
        .filter(|f| f.p_block.min(f.p_whole) <= report_p)
    {
        if f.name != current {
            println!("\n{}:", f.name);
            current = f.name.clone();
        }
        let c = &f.cluster;
        println!(
            "  {:<26} {:>5}-{:<5} {:>2} of {:>2} sites (expected {:>5.2} in span)  score {:>5.1}  p_whole {:.2}  p_block {:.2}  spacing {:>5.1} ± {:<5.1} (CV {:.2})",
            f.class, c.start, c.end, c.sites, f.total_sites, c.expected, c.score, f.p_whole, f.p_block, c.mean_spacing, c.spacing_sd, c.spacing_cv()
        );
        println!("      {}", f.sequence_of_sites.join(" "));
    }
}

fn run_benchmark(library: &Library, found: &[Found]) {
    // True positive instance starts by (accession, class)
    let mut tp: HashMap<(String, String), Vec<usize>> = HashMap::new();
    for (name, class) in &library.elms {
        for inst in class.instances.iter().filter(|i| i.logic == "TP") {
            if let Ok(s) = inst.start.parse() {
                tp.entry((inst.id.clone(), name.clone()))
                    .or_default()
                    .push(s);
            }
        }
    }
    let scores: &[(&str, ScoreFn)] = &[
        ("sites (count)", |f| f.total_sites as f64),
        ("sites / expected", |f| {
            f.total_sites as f64 / f.total_expected.max(1e-12)
        }),
        ("cluster score", |f| f.cluster.score),
        ("p_whole", |f| -f.p_whole.log10()),
        ("p_block", |f| -f.p_block.log10()),
    ];
    for (title, keep) in [
        ("all classes", (|_: &Found| true) as fn(&Found) -> bool),
        ("excluding MOD_N-GLC_1", |f: &Found| {
            f.class != "MOD_N-GLC_1"
        }),
    ] {
        let labelled: Vec<(&Found, bool)> = found
            .iter()
            .filter(|f| keep(f))
            .filter_map(|f| {
                let n = tp
                    .get(&(f.protein.clone(), f.class.clone()))
                    .map_or(0, |v| v.len());
                match n {
                    0 => Some((f, false)),
                    n if n >= 3 => Some((f, true)),
                    _ => None,
                }
            })
            .collect();
        let positives = labelled.iter().filter(|l| l.1).count();
        println!(
            "\n{title}: {} (protein, class) pairs, {positives} with ≥3 true positive instances",
            labelled.len()
        );
        println!("{:<18} {:>8} {:>8}", "score", "AUC", "AP");
        for (name, f) in scores {
            let scored: Vec<(f64, bool)> = labelled.iter().map(|(x, y)| (f(x), *y)).collect();
            println!(
                "{name:<18} {:>8.3} {:>8.3}",
                auc(&scored),
                average_precision(&scored)
            );
        }
        // How much of the annotated instances the best cluster covers
        let (mut inside, mut total) = (0, 0);
        for (f, _) in labelled.iter().filter(|l| l.1) {
            for s in &tp[&(f.protein.clone(), f.class.clone())] {
                total += 1;
                if *s >= f.cluster.start && *s <= f.cluster.end {
                    inside += 1;
                }
            }
        }
        println!("positives: {inside} of {total} true positive instances ({:.0}%) fall inside the best cluster", 100.0 * inside as f64 / total.max(1) as f64);
        let _ = labelled.iter().map(|l| l.0.sites.len()).sum::<usize>();
    }
    println!("\n(AP baseline = fraction of positives)");
}

fn auc(scored: &[(f64, bool)]) -> f64 {
    let mut v: Vec<&(f64, bool)> = scored.iter().collect();
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let (mut rank_sum, mut i) = (0.0, 0);
    while i < v.len() {
        let mut j = i;
        while j < v.len() && v[j].0 == v[i].0 {
            j += 1;
        }
        rank_sum += (i + j + 1) as f64 / 2.0 * v[i..j].iter().filter(|x| x.1).count() as f64;
        i = j;
    }
    let pos = v.iter().filter(|x| x.1).count() as f64;
    let neg = v.len() as f64 - pos;
    (rank_sum - pos * (pos + 1.0) / 2.0) / (pos * neg)
}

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
    ap / total
}
