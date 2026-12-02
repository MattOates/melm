//! Command line options, kept identical to the Perl melm's Getopt::Long
//! options (same short letters, long names and value types).

use clap::Parser;

#[derive(Parser, Debug, Default)]
#[command(
    name = "melm",
    disable_help_flag = true,
    disable_version_flag = true,
    // Getopt::Long accepts unambiguous abbreviations, e.g. --upd for --update
    infer_long_args = true
)]
pub struct Options {
    /// this message
    #[arg(short = 'h', long = "help")]
    pub help: bool,
    /// receive information about what melm is doing
    #[arg(short = 'v', long = "verbose")]
    pub verbose: bool,
    /// download and start using the latest class definitions from ELM.eu.org
    #[arg(short = 'u', long = "update")]
    pub update: bool,
    /// upgrade mELM to the latest version from GitHub.com/MattOates/melm
    #[arg(short = 'U', long = "upgrade")]
    pub upgrade: bool,
    /// get TSV output for the current ELM classes library melm is using
    #[arg(short = 'c', long = "list-classes")]
    pub list_classes: bool,
    /// get TSV output of all the ELM instances held in the melm cache
    #[arg(short = 'i', long = "list-instances")]
    pub list_instances: bool,
    /// output a TSV of all the ELM assignments made per sequence instead of masking
    #[arg(short = 'a', long = "assign")]
    pub assign: bool,
    /// produce GFF3 output when using --assign
    #[arg(short = 'G', long = "GFF3")]
    pub gff3: bool,
    /// filter out ELM classes based on their annotated expectation
    #[arg(short = 'E', long = "max-class-expect", value_name = "E")]
    pub max_class_expect: Option<f64>,
    /// when masking use 'x' characters instead of lower case (soft masking)
    #[arg(short = 'X', long = "hard-mask")]
    pub hard_mask: bool,
    /// mask the motif rich regions instead of the sequence free of motifs
    #[arg(short = 'm', long = "mask-motifs")]
    pub mask_motifs: bool,
    /// threshold number of elms per residue assigned to mask on
    #[arg(short = 'n', long = "num-elms", value_name = "N")]
    pub num_elms: Option<u32>,
    /// minimum complexity rate (entropy rate) to assign an ELM
    #[arg(short = 'C', long = "min-elm-complexity", value_name = "C")]
    pub min_elm_complexity: Option<f64>,
    /// maximum probability of an ELM match
    #[arg(short = 'P', long = "max-elm-probability", value_name = "P")]
    pub max_elm_probability: Option<f64>,
    /// exclude matches identical to known false positive instances of the class
    #[arg(short = 'l', long = "logic-filter")]
    pub logic_filter: bool,
    /// only include ELM classes of a given type: CLV, DEG, DOC, LIG, MOD or TRG
    #[arg(short = 't', long = "type", value_name = "TYPE")]
    pub r#type: Option<String>,
    /// only keep ELMs overlapping an ANCHOR predicted MoRF region
    #[arg(short = 'M', long = "morf-filter")]
    pub morf_filter: bool,
    /// only keep ELMs overlapping an IUPred (via ANCHOR) disordered region
    #[arg(short = 'D', long = "disorder-filter")]
    pub disorder_filter: bool,
    /// location of the ANCHOR data path
    #[arg(short = 'd', long = "anchor-datapath", value_name = "DIR")]
    pub anchor_datapath: Option<String>,
    /// only use ELM classes associated with this GO ID
    #[arg(short = 'g', long = "go-filter", value_name = "GO_ID")]
    pub go_filter: Option<String>,
    /// only use ELM classes with a true positive instance in this organism
    #[arg(short = 'o', long = "organism-filter", value_name = "ORGANISM")]
    pub organism_filter: Option<String>,
    /// sequence files to mask or assign
    #[arg(value_name = "SEQ FILES")]
    pub files: Vec<String>,
}

/// Long options that are on/off flags (Getopt `name!`), with their short letter
const FLAGS: &[(&str, char)] = &[
    ("help", 'h'),
    ("verbose", 'v'),
    ("update", 'u'),
    ("upgrade", 'U'),
    ("list-classes", 'c'),
    ("list-instances", 'i'),
    ("assign", 'a'),
    ("GFF3", 'G'),
    ("hard-mask", 'X'),
    ("mask-motifs", 'm'),
    ("logic-filter", 'l'),
    ("morf-filter", 'M'),
    ("disorder-filter", 'D'),
];
/// Long options that take a value
const VALUED: &[&str] = &[
    "max-class-expect",
    "num-elms",
    "min-elm-complexity",
    "max-elm-probability",
    "type",
    "anchor-datapath",
    "go-filter",
    "organism-filter",
];

/// Resolve a long option name the way Getopt::Long does: exact, or an
/// unambiguous prefix
fn resolve(name: &str) -> Option<&'static str> {
    let all = FLAGS.iter().map(|(n, _)| *n).chain(VALUED.iter().copied());
    if let Some(exact) = all.clone().find(|n| *n == name) {
        return Some(exact);
    }
    let mut matches = all.filter(|n| n.starts_with(name));
    match (matches.next(), matches.next()) {
        (Some(only), None) if !name.is_empty() => Some(only),
        _ => None,
    }
}

/// Rewrite Getopt::Long conventions clap doesn't know into ones it does:
///   -assign, -type=MOD     single dash long options become --assign, --type=MOD
///   --no-assign, --noassign  negated flags turn the flag back off
pub fn normalize_args(args: impl IntoIterator<Item = String>) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let mut args = args.into_iter();
    if let Some(program) = args.next() {
        out.push(program);
    }
    let mut rest_are_files = false;
    let mut expect_value = false;
    for arg in args {
        if rest_are_files || expect_value || arg == "-" || !arg.starts_with('-') {
            expect_value = false;
            out.push(arg);
            continue;
        }
        if arg == "--" {
            rest_are_files = true;
            out.push(arg);
            continue;
        }
        let body = arg.trim_start_matches('-');
        let (name, value) = match body.split_once('=') {
            Some((n, v)) => (n, Some(v)),
            None => (body, None),
        };
        // Single letter short options (-a, -n 2, -n2) pass straight through
        let is_long = arg.starts_with("--") || name.chars().count() > 1;
        if !is_long {
            let letter = name.chars().next().unwrap_or_default();
            expect_value =
                value.is_none() && name.chars().count() == 1 && "EnCPtdgo".contains(letter);
            out.push(arg);
            continue;
        }
        let negated = name
            .strip_prefix("no-")
            .or_else(|| name.strip_prefix("no"))
            .and_then(resolve);
        match (resolve(name), negated) {
            (Some(long), _) => {
                expect_value = value.is_none() && VALUED.contains(&long);
                out.push(match value {
                    Some(v) => format!("--{long}={v}"),
                    None => format!("--{long}"),
                });
            }
            (None, Some(long)) if FLAGS.iter().any(|(n, _)| *n == long) => {
                // Turn the flag off: drop it if it was given earlier
                let short = FLAGS
                    .iter()
                    .find(|(n, _)| *n == long)
                    .map(|(_, c)| format!("-{c}"))
                    .unwrap();
                let long_form = format!("--{long}");
                out.retain(|a| *a != long_form && *a != short);
            }
            _ => out.push(arg), // let clap report it
        }
    }
    out
}

pub const HELP: &str = include_str!("help.txt");
pub const USAGE: &str = include_str!("usage.txt");

#[cfg(test)]
mod tests {
    use super::*;

    fn norm(args: &[&str]) -> Vec<String> {
        normalize_args(
            std::iter::once("melm")
                .chain(args.iter().copied())
                .map(String::from),
        )[1..]
            .to_vec()
    }

    #[test]
    fn getopt_long_conventions() {
        assert_eq!(
            norm(&["-assign", "-type=MOD", "x.fa"]),
            ["--assign", "--type=MOD", "x.fa"]
        );
        assert_eq!(
            norm(&["--upd", "--num", "2"]),
            ["--update", "--num-elms", "2"]
        );
        assert_eq!(
            norm(&["-a", "--no-assign", "-l", "--nologic-filter"]),
            Vec::<String>::new()
        );
        assert_eq!(
            norm(&["-n", "2", "-t", "-weird-file.fa"]),
            ["-n", "2", "-t", "-weird-file.fa"]
        );
        assert_eq!(norm(&["--", "-assign"]), ["--", "-assign"]);
    }
}
