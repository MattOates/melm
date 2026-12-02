//! Reading and writing FASTA. The Perl melm reads any BioPerl format; this
//! version reads FASTA, which is what melm is used with in practice.

use std::io::{self, BufRead, Write};

#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub id: String,
    pub description: String,
    pub sequence: String,
}

/// Read every record of a FASTA file
pub fn read(path: &str) -> Result<Vec<Record>, String> {
    let file = std::fs::File::open(path).map_err(|e| format!("Could not open {path}: {e}"))?;
    parse(io::BufReader::new(file)).map_err(|e| format!("{path}: {e}"))
}

pub fn parse(reader: impl BufRead) -> Result<Vec<Record>, String> {
    let mut records: Vec<Record> = Vec::new();
    for line in reader.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let line = line.trim_end_matches('\r');
        if let Some(header) = line.strip_prefix('>') {
            let header = header.trim();
            let (id, description) = header
                .split_once(char::is_whitespace)
                .unwrap_or((header, ""));
            records.push(Record {
                id: id.to_string(),
                description: description.trim().to_string(),
                sequence: String::new(),
            });
        } else if line.trim().is_empty() || line.starts_with(';') {
            continue;
        } else if let Some(record) = records.last_mut() {
            record
                .sequence
                .extend(line.chars().filter(|c| !c.is_whitespace()));
        } else {
            return Err("not a FASTA file (this version of melm reads FASTA only)".into());
        }
    }
    Ok(records)
}

/// Write a record as BioPerl does: ">id description", sequence in 60 column lines
pub fn write(out: &mut impl Write, record: &Record) -> io::Result<()> {
    if record.description.is_empty() {
        writeln!(out, ">{}", record.id)?;
    } else {
        writeln!(out, ">{} {}", record.id, record.description)?;
    }
    let bytes = record.sequence.as_bytes();
    if bytes.is_empty() {
        // BioPerl writes an empty sequence as a blank line
        return out.write_all(b"\n");
    }
    for chunk in bytes.chunks(60) {
        out.write_all(chunk)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trips() {
        let records = parse(io::Cursor::new(
            ">sp|P1|X some protein\nMAK\nPPL\r\n\n>two\nKK\n",
        ))
        .unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].id, "sp|P1|X");
        assert_eq!(records[0].description, "some protein");
        assert_eq!(records[0].sequence, "MAKPPL");
        let mut out = Vec::new();
        write(
            &mut out,
            &Record {
                id: "x".into(),
                description: String::new(),
                sequence: "A".repeat(61),
            },
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            format!(">x\n{}\nA\n", "A".repeat(60))
        );

        let mut out = Vec::new();
        let empty = Record {
            id: "empty".into(),
            description: String::new(),
            sequence: String::new(),
        };
        write(&mut out, &empty).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), ">empty\n\n");
    }

    #[test]
    fn rejects_non_fasta() {
        assert!(parse(io::Cursor::new("LOCUS  X\n")).is_err());
    }
}
