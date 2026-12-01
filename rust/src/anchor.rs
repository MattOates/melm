//! Running ANCHOR (with its bundled IUPred) for the MoRF and disorder filters.
//! Mirrors lib/ELM/Anchor.pm.

use crate::assign::Regions;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// Find an executable on PATH
fn which(program: &str) -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    std::env::split_paths(&path)
        .map(|dir| dir.join(program))
        .find(|p| p.is_file())
}

pub struct Anchor {
    pub datapath: Option<PathBuf>,
}

impl Anchor {
    /// The data path defaults to the directory holding the `anchor` binary
    pub fn new(datapath: Option<&str>) -> Anchor {
        let datapath = datapath
            .filter(|d| !d.is_empty())
            .map(PathBuf::from)
            .or_else(|| which("anchor").and_then(|p| p.parent().map(Path::to_path_buf)));
        Anchor { datapath }
    }

    pub fn check_installation(&self) -> Result<(), String> {
        if which("anchor").is_none() {
            return Err("ANCHOR is not installed on this machine, you can get it from http://anchor.enzim.hu/".into());
        }
        match &self.datapath {
            Some(dir) if dir.is_dir() => Ok(()),
            other => Err(format!(
                "ANCHOR data path {} is not a directory, set it with --anchor-datapath",
                other
                    .as_ref()
                    .map(|d| d.display().to_string())
                    .unwrap_or_else(|| "(none)".into())
            )),
        }
    }

    /// Predicted MoRF (binding) regions and IUPred disordered regions
    /// (runs of residues with IUPred >= 0.5)
    pub fn predict(&self, sequence: &str) -> Result<Regions, String> {
        let datapath = self
            .datapath
            .as_ref()
            .ok_or("No ANCHOR data path available, is ANCHOR installed?")?;
        let mut child = Command::new("anchor")
            .arg("-d")
            .arg(datapath)
            .args(["-v", "/dev/stdin"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("ANCHOR failed to run: {e}"))?;
        child
            .stdin
            .take()
            .unwrap()
            .write_all(format!(">test\n{sequence}\n").as_bytes())
            .map_err(|e| format!("ANCHOR failed to run: {e}"))?;
        let output = child
            .wait_with_output()
            .map_err(|e| format!("ANCHOR failed to run: {e}"))?;
        if !output.status.success() {
            return Err(format!(
                "ANCHOR failed to run ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            ));
        }
        Ok(parse_output(&String::from_utf8_lossy(&output.stdout)))
    }
}

/// Parse ANCHOR's verbose output: a "# Predicted binding regions" table of
/// "#  Nr  Start  End  Length" rows, then per residue rows of
/// "position residue anchor_probability anchor_output iupred_probability ..."
pub fn parse_output(text: &str) -> Regions {
    let mut regions = Regions::default();
    let mut iupred = Vec::new();
    let mut in_binding_table = false;
    for line in text.lines() {
        if line.starts_with("# Predicted binding regions") {
            in_binding_table = true;
            continue;
        }
        if let Some(rest) = line.strip_prefix('#') {
            if in_binding_table {
                let fields: Vec<&str> = rest.split_whitespace().collect();
                if fields.is_empty() {
                    in_binding_table = false; // a lone "#" ends the table
                } else if let [nr, start, end, ..] = fields[..] {
                    if let (Ok(_), Ok(start), Ok(end)) =
                        (nr.parse::<u32>(), start.parse(), end.parse())
                    {
                        regions.morf.push((start, end));
                    }
                }
            }
            continue;
        }
        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.len() >= 5 {
            if let Ok(p) = fields[4].parse::<f64>() {
                iupred.push(p);
            }
        }
    }
    let mut run_start = None;
    for (i, p) in iupred.iter().enumerate() {
        match (*p >= 0.5, run_start) {
            (true, None) => run_start = Some(i + 1),
            (false, Some(s)) => {
                regions.disorder.push((s, i));
                run_start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = run_start {
        regions.disorder.push((s, iupred.len()));
    }
    regions
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_anchor_output() {
        let out = "# ANCHOR\n# Predicted binding regions\n#\tNr.\tStart\tEnd\tLength\n#\t1\t3\t6\t4\n#\n# Columns:\n\
                   1 M 0.5 0 0.9 0 0 0 0\n2 K 0.5 0 0.9 0 0 0 0\n3 K 0.5 0 0.1 0 0 0 0\n4 P 0.5 0 0.8 0 0 0 0\n";
        let r = parse_output(out);
        assert_eq!(r.morf, vec![(3, 6)]);
        assert_eq!(r.disorder, vec![(1, 2), (4, 4)]);
    }

    #[test]
    fn parses_no_binding_regions() {
        let r =
            parse_output("# ANCHOR\n# Predicted binding regions\n#\tNone\n#\n1 M 0.5 0 0.2 0\n");
        assert!(r.morf.is_empty());
        assert!(r.disorder.is_empty());
    }
}
