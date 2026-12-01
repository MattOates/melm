//! The local ELM library: loading and saving the JSON cache shared with the
//! Perl melm (`~/.elm.json`), and downloading it from elm.eu.org.

use serde::{Deserialize, Deserializer, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::time::Duration;

pub const CACHE_FORMAT: &str = "melm-elm-library";
pub const CACHE_FORMAT_VERSION: u64 = 1;

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Library {
    #[serde(default = "default_format")]
    pub format: String,
    #[serde(default)]
    pub format_version: u64,
    #[serde(default, deserialize_with = "opt_string")]
    pub classes_version: Option<String>,
    #[serde(default, deserialize_with = "opt_string")]
    pub instances_version: Option<String>,
    #[serde(default, deserialize_with = "opt_string")]
    pub go_terms_version: Option<String>,
    #[serde(default)]
    pub elms: BTreeMap<String, ElmClass>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ElmClass {
    #[serde(default, deserialize_with = "string")]
    pub accession: String,
    #[serde(default, deserialize_with = "string")]
    pub elm_name: String,
    #[serde(default, deserialize_with = "string")]
    pub site: String,
    #[serde(default, rename = "type", deserialize_with = "string")]
    pub kind: String,
    #[serde(default, deserialize_with = "string")]
    pub description: String,
    #[serde(default, deserialize_with = "opt_string")]
    pub regex: Option<String>,
    #[serde(default, deserialize_with = "opt_string")]
    pub probability: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub instances: Vec<Instance>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub go_terms: Vec<GoTerm>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Instance {
    #[serde(default, deserialize_with = "string")]
    pub accession: String,
    /// Primary UniProt accession
    #[serde(default, deserialize_with = "string")]
    pub id: String,
    #[serde(default, deserialize_with = "string")]
    pub start: String,
    #[serde(default, deserialize_with = "string")]
    pub end: String,
    /// TP, FP, TN or U
    #[serde(default, deserialize_with = "string")]
    pub logic: String,
    #[serde(default, deserialize_with = "string")]
    pub seq: String,
    #[serde(default, deserialize_with = "string")]
    pub organism: String,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GoTerm {
    #[serde(default, deserialize_with = "string")]
    pub go_id: String,
    #[serde(default, deserialize_with = "string")]
    pub go_term: String,
}

fn default_format() -> String {
    CACHE_FORMAT.to_string()
}

// The Perl writer may store numbers or strings for the same field
// (JSON::PP follows how the value was last used), so accept either.
fn scalar_to_string(value: serde_json::Value) -> Option<String> {
    match value {
        serde_json::Value::Null => None,
        serde_json::Value::String(s) => Some(s),
        serde_json::Value::Bool(b) => Some(if b { "1".into() } else { String::new() }),
        other => Some(other.to_string()),
    }
}
fn opt_string<'de, D: Deserializer<'de>>(d: D) -> Result<Option<String>, D::Error> {
    Ok(scalar_to_string(serde_json::Value::deserialize(d)?))
}
fn string<'de, D: Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    Ok(scalar_to_string(serde_json::Value::deserialize(d)?).unwrap_or_default())
}

pub fn home_dir() -> PathBuf {
    std::env::var_os("HOME")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("."))
}

pub fn default_library_path() -> PathBuf {
    home_dir().join(".elm.json")
}

/// Where ELM data is downloaded from; MELM_ELM_URL overrides it (mirrors, testing).
/// Plain HTTP on purpose: elm.eu.org's TLS certificate expired in 2021.
pub fn elm_base_url() -> String {
    std::env::var("MELM_ELM_URL")
        .unwrap_or_else(|_| "http://elm.eu.org".to_string())
        .trim_end_matches('/')
        .to_string()
}

impl Library {
    pub fn is_loaded(&self) -> bool {
        self.classes_version.is_some()
    }

    /// Load the JSON cache, or None if it doesn't exist.
    pub fn load(path: &Path) -> Result<Option<Library>, String> {
        let text = match std::fs::read_to_string(path) {
            Ok(text) => text,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => {
                return Err(format!(
                    "Could not read ELM library {}: {e}",
                    path.display()
                ))
            }
        };
        let corrupt = || {
            format!(
                "The ELM library at {} is unreadable or corrupt, delete it and run `melm --update`",
                path.display()
            )
        };
        if !text.trim_start().starts_with('{') {
            return Err(corrupt());
        }
        let library: Library = serde_json::from_str(&text).map_err(|_| corrupt())?;
        if library.format_version > CACHE_FORMAT_VERSION {
            return Err(format!(
                "The ELM library at {} was written by a newer melm, run `melm --update` or upgrade melm",
                path.display()
            ));
        }
        Ok(Some(library))
    }

    /// Atomically write the JSON cache (temp file + rename), sorted for stable diffs.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        let mut out = self.clone();
        out.format = CACHE_FORMAT.to_string();
        out.format_version = CACHE_FORMAT_VERSION;
        let json = serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?;
        let tmp = path.with_extension(format!("json.new.{}", std::process::id()));
        std::fs::write(&tmp, json + "\n")
            .map_err(|e| format!("Could not write {}: {e}", tmp.display()))?;
        std::fs::rename(&tmp, path).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            format!("Could not replace {}: {e}", path.display())
        })
    }

    /// Download the whole library from elm.eu.org (or MELM_ELM_URL).
    pub fn download() -> Result<Library, String> {
        let base = elm_base_url();
        let mut library = Library::default();

        let classes = get_www(&format!("{base}/elms/elms_index.tsv"))?;
        library.parse_classes(&classes);
        eprintln!(
            "Updated ELM library to version {}",
            library.classes_version.as_deref().unwrap_or("?")
        );

        eprintln!("Downloading instance protein sequences from ELM.");
        let fasta = get_www(&format!("{base}/instances.fasta?q=*"))?;
        let instances = get_www(&format!("{base}/instances.tsv?q=*"))?;
        library.parse_instances(&instances, &parse_instance_fasta(&fasta));
        eprintln!(
            "Instances data updated to version {}.",
            library.instances_version.as_deref().unwrap_or("?")
        );

        let go_terms = get_www(&format!("{base}/goterms.tsv"))?;
        library.parse_go_terms(&go_terms);
        eprintln!(
            "GO data updated to version {}.",
            library.go_terms_version.as_deref().unwrap_or("?")
        );

        Ok(library)
    }

    /// Accession, ELMIdentifier, FunctionalSiteName, Description, Regex, Probability, ...
    pub fn parse_classes(&mut self, tsv: &str) {
        for record in records(tsv) {
            if let Some(v) = version_line(&record, "#ELM_Classes_Download_Version") {
                self.classes_version = Some(v);
            }
            if record.starts_with('#') || record.starts_with("\"Accession") {
                continue;
            }
            let record = record.replace('"', "");
            let f: Vec<&str> = record.split('\t').collect();
            if f.len() < 6 || f[1].is_empty() {
                continue;
            }
            let name = f[1].to_string();
            let class = ElmClass {
                accession: f[0].to_string(),
                elm_name: name.clone(),
                site: f[2].to_string(),
                kind: name.split('_').next().unwrap_or_default().to_string(),
                description: f[3].to_string(),
                regex: Some(f[4].to_string()),
                probability: Some(f[5].to_string()),
                ..Default::default()
            };
            self.elms.insert(name, class);
        }
    }

    /// Accession, ELMType, ELMIdentifier, ProteinName, Primary_Acc, Accessions,
    /// Start, End, References, Methods, InstanceLogic, PDB, Organism
    pub fn parse_instances(&mut self, tsv: &str, sequences: &HashMap<String, String>) {
        for record in records(tsv) {
            if let Some(v) = version_line(&record, "#ELM_Instance_Download_Version") {
                self.instances_version = Some(v);
            }
            if record.starts_with('#') || record.starts_with("\"Accession") {
                continue;
            }
            let record = record.replace('"', "");
            let f: Vec<&str> = record.split('\t').collect();
            if f.len() < 13 {
                continue;
            }
            let Some(class) = self.elms.get_mut(f[2]) else {
                continue;
            };
            let (start, end) = (f[6].parse::<usize>().ok(), f[7].parse::<usize>().ok());
            let seq = match (sequences.get(f[4]), start, end) {
                (Some(s), Some(start), Some(end))
                    if start >= 1 && end >= start && end <= s.len() =>
                {
                    s[start - 1..end].to_string()
                }
                _ => String::new(),
            };
            let logic = match f[10] {
                "false positive" => "FP",
                "true negative" => "TN",
                "true positive" => "TP",
                "unknown" => "U",
                other => other,
            };
            class.instances.push(Instance {
                accession: f[0].to_string(),
                id: f[4].to_string(),
                start: f[6].to_string(),
                end: f[7].to_string(),
                logic: logic.to_string(),
                seq,
                organism: f[12].to_string(),
            });
        }
    }

    /// ELM identifier, GO ID, GO term
    pub fn parse_go_terms(&mut self, tsv: &str) {
        for record in records(tsv) {
            if let Some(v) = version_line(&record, "#ELM_GOTERMs_Download_Version") {
                self.go_terms_version = Some(v);
            }
            if record.starts_with('#') || record.starts_with("\"ELM") {
                continue;
            }
            let record = record.replace('"', "");
            let f: Vec<&str> = record.split('\t').collect();
            if f.len() < 3 {
                continue;
            }
            if let Some(class) = self.elms.get_mut(f[0]) {
                class.go_terms.push(GoTerm {
                    go_id: f[1].trim_start_matches("GO:").to_string(),
                    go_term: f[2].to_string(),
                });
            }
        }
    }
}

/// Lines with CR stripped, skipping blank ones
fn records(text: &str) -> impl Iterator<Item = String> + '_ {
    text.split('\n')
        .map(|l| l.replace('\r', ""))
        .filter(|l| !l.trim().is_empty())
}

fn version_line(record: &str, prefix: &str) -> Option<String> {
    record
        .strip_prefix(prefix)
        .and_then(|rest| rest.split(": ").nth(1))
        .map(|v| v.trim().to_string())
}

/// ELM's instances FASTA: ">sp|P12345|NAME ..." headers; keyed by UniProt accession
pub fn parse_instance_fasta(fasta: &str) -> HashMap<String, String> {
    let mut sequences = HashMap::new();
    for record in fasta.split('>') {
        let mut lines = record.lines();
        let Some(header) = lines.next() else { continue };
        let Some(id) = header.split('|').nth(1) else {
            continue;
        };
        let seq: String = lines
            .flat_map(|l| l.chars())
            .filter(|c| !c.is_whitespace())
            .collect();
        sequences.insert(id.to_string(), seq);
    }
    sequences
}

/// Fetch a URL as text, waiting up to 10 minutes (ELM can be very slow to respond).
pub fn get_www(url: &str) -> Result<String, String> {
    let fail = |detail: String| {
        format!(
            "Failed whilst contacting {url}: {detail}\n\
             If ELM can't be reached, download https://raw.githubusercontent.com/MattOates/melm/master/.elm.json and save it as ~/.elm.json"
        )
    };
    let agent = ureq::AgentBuilder::new()
        .timeout(Duration::from_secs(600))
        .user_agent(concat!("melm/", env!("CARGO_PKG_VERSION")))
        .build();
    let response = agent.get(url).call().map_err(|e| fail(e.to_string()))?;
    let mut bytes = Vec::new();
    response
        .into_reader()
        .read_to_end(&mut bytes)
        .map_err(|e| fail(e.to_string()))?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    const CLASSES: &str = "#ELM_Classes_Download_Version: 1.4\n\
        \"Accession\"\t\"ELMIdentifier\"\t\"FunctionalSiteName\"\t\"Description\"\t\"Regex\"\t\"Probability\"\t\"#Instances\"\t\"#Instances_in_PDB\"\r\n\
        \"ELME000001\"\t\"LIG_Test_1\"\t\"Test site\"\t\"A test, with \u{3b2}\"\t\"P..P\"\t\"0.001\"\t\"2\"\t\"0\"\r\n";

    #[test]
    fn parses_classes_instances_and_go_terms() {
        let mut lib = Library::default();
        lib.parse_classes(CLASSES);
        assert_eq!(lib.classes_version.as_deref(), Some("1.4"));
        let class = &lib.elms["LIG_Test_1"];
        assert_eq!(class.kind, "LIG");
        assert_eq!(class.regex.as_deref(), Some("P..P"));
        assert_eq!(class.description, "A test, with \u{3b2}");

        let seqs = parse_instance_fasta(">sp|P00001|A_HUMAN\nMPAAP\nKG\n");
        assert_eq!(seqs["P00001"], "MPAAPKG");
        lib.parse_instances(
            "#ELM_Instance_Download_Version: 1.4\r\n\"ELMI1\"\t\"LIG\"\t\"LIG_Test_1\"\t\"A\"\t\"P00001\"\t\"P00001\"\t\"2\"\t\"5\"\t\"1\"\t\"x\"\t\"false positive\"\t\"\"\t\"Homo sapiens\"\r\n",
            &seqs,
        );
        assert_eq!(lib.instances_version.as_deref(), Some("1.4"));
        let inst = &lib.elms["LIG_Test_1"].instances[0];
        assert_eq!((inst.seq.as_str(), inst.logic.as_str()), ("PAAP", "FP"));

        lib.parse_go_terms("#ELM_GOTERMs_Download_Version: 1.0\n\"ELM\"\t\"GOTerm ID\"\t\"GOTerm Title\"\n\"LIG_Test_1\"\t\"GO:0005634\"\t\"nucleus\"\n");
        assert_eq!(lib.go_terms_version.as_deref(), Some("1.0"));
        assert_eq!(lib.elms["LIG_Test_1"].go_terms[0].go_id, "0005634");
    }

    #[test]
    fn reads_perl_written_numbers_as_strings() {
        let json = r#"{"format":"melm-elm-library","format_version":1,"classes_version":"1.4",
            "elms":{"X_1":{"regex":"KK","probability":0.5,"instances":[{"start":2,"end":5,"logic":"TP"}]}}}"#;
        let lib: Library = serde_json::from_str(json).unwrap();
        assert_eq!(lib.elms["X_1"].probability.as_deref(), Some("0.5"));
        assert_eq!(lib.elms["X_1"].instances[0].start, "2");
    }
}
