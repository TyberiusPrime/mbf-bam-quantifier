//! Restrict 'coding' genes in a GTF to their 'coding' transcripts.
//!
//! For every gene whose `gene_attribute` is one of `values` (e.g. gene_biotype == protein_coding),
//! all lines belonging to transcripts whose `transcript_attribute` is not one of `values`
//! are removed. Lines of all other genes, gene-level lines, and comments are passed through
//! byte-for-byte.
//!
//! GTF only - GFF3 keeps biotypes on parent features, which we do not resolve.

use anyhow::{Context, Result, bail};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenesWithoutCodingTranscripts {
    /// abort, listing the genes. The default - the user has to decide.
    Fail,
    /// leave these genes untouched
    Keep,
    /// remove every line of these genes
    Drop,
}

impl std::str::FromStr for GenesWithoutCodingTranscripts {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self> {
        match s {
            "fail" => Ok(Self::Fail),
            "keep" => Ok(Self::Keep),
            "drop" => Ok(Self::Drop),
            _ => bail!("Invalid value '{s}' for --genes-without-coding-transcripts. Must be one of fail, keep, drop"),
        }
    }
}

#[derive(Debug, Clone)]
pub struct RestrictConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub gene_attribute: String,
    pub transcript_attribute: String,
    /// attribute values considered 'coding', for both genes and transcripts
    pub values: Vec<String>,
    pub genes_without_coding_transcripts: GenesWithoutCodingTranscripts,
}

impl RestrictConfig {
    fn is_coding(&self, value: &str) -> bool {
        self.values.iter().any(|v| v == value)
    }

    fn values_for_display(&self) -> String {
        self.values
            .iter()
            .map(|v| format!("'{v}'"))
            .collect::<Vec<_>>()
            .join(" or ")
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
pub struct RestrictStats {
    pub lines_in: usize,
    pub lines_out: usize,
    pub coding_genes: usize,
    pub transcripts_removed: usize,
    pub genes_without_coding_transcripts: usize,
}

pub const USAGE: &str = "Usage:
    mbf-restrict-gtf-to-coding
        --input <in.gtf[.gz]>
        --output <out.gtf[.gz]>          # .gz/.zst suffix compresses
        --gene-attribute <name>          # e.g. gene_biotype (Ensembl) or gene_type (GENCODE)
        --transcript-attribute <name>    # e.g. transcript_biotype (Ensembl) or transcript_type (GENCODE)
        --value <value>                  # e.g. protein_coding. Repeat to accept several,
                                         # e.g. --value protein_coding --value protein_coding_LoF
        [--genes-without-coding-transcripts fail|keep|drop]  # default: fail

Restricts genes whose <gene-attribute> is one of the <value>s to the transcripts
whose <transcript-attribute> is one of the <value>s. Other genes are left alone.
GTF only.
";

pub fn parse_args(args: &[String]) -> Result<RestrictConfig> {
    let mut map: HashMap<&str, &str> = HashMap::new();
    let mut values: Vec<String> = Vec::new();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let key = match arg.as_str() {
            k @ ("--input"
            | "--output"
            | "--gene-attribute"
            | "--transcript-attribute"
            | "--value"
            | "--genes-without-coding-transcripts") => k,
            other => bail!("Unknown argument: {other}"),
        };
        let value = it
            .next()
            .with_context(|| format!("Missing value for {key}"))?;
        if key == "--value" {
            if value.is_empty() {
                bail!("--value must not be empty");
            }
            if values.contains(value) {
                bail!("--value '{value}' given more than once");
            }
            values.push(value.clone());
            continue;
        }
        if map.insert(key, value.as_str()).is_some() {
            bail!("{key} given more than once");
        }
    }
    let required = |key: &str| -> Result<String> {
        let v = map
            .get(key)
            .with_context(|| format!("Missing required argument {key}"))?;
        if v.is_empty() {
            bail!("{key} must not be empty");
        }
        Ok(v.to_string())
    };
    let input = required("--input")?.into();
    let output = required("--output")?.into();
    let gene_attribute = required("--gene-attribute")?;
    let transcript_attribute = required("--transcript-attribute")?;
    if values.is_empty() {
        bail!("Missing required argument --value");
    }
    Ok(RestrictConfig {
        input,
        output,
        gene_attribute,
        transcript_attribute,
        values,
        genes_without_coding_transcripts: map
            .get("--genes-without-coding-transcripts")
            .map(|x| x.parse())
            .transpose()?
            .unwrap_or(GenesWithoutCodingTranscripts::Fail),
    })
}

/// Parse a GTF attribute column (`key "value"; key2 value2;`) into (key, value) pairs.
/// Quotes are removed, semicolons inside quotes are respected.
fn parse_attributes(col: &str) -> Result<Vec<(&str, &str)>> {
    let mut out = Vec::new();
    let bytes = col.as_bytes();
    let mut pos = 0;
    let len = bytes.len();
    loop {
        while pos < len && (bytes[pos] == b' ' || bytes[pos] == b';') {
            pos += 1;
        }
        if pos >= len {
            break;
        }
        let key_start = pos;
        while pos < len && bytes[pos] != b' ' && bytes[pos] != b';' {
            pos += 1;
        }
        let key = &col[key_start..pos];
        if key.contains('=') {
            bail!("Attribute '{key}' looks like GFF3 (key=value). Only GTF is supported");
        }
        while pos < len && bytes[pos] == b' ' {
            pos += 1;
        }
        if pos >= len || bytes[pos] == b';' {
            bail!("Attribute '{key}' has no value");
        }
        let value = if bytes[pos] == b'"' {
            let value_start = pos + 1;
            let end = col[value_start..]
                .find('"')
                .with_context(|| format!("Unterminated quote in value of attribute '{key}'"))?;
            pos = value_start + end + 1;
            &col[value_start..value_start + end]
        } else {
            let value_start = pos;
            while pos < len && bytes[pos] != b';' {
                pos += 1;
            }
            col[value_start..pos].trim_end()
        };
        out.push((key, value));
    }
    Ok(out)
}

struct ParsedLine<'a> {
    gene_id: &'a str,
    transcript_id: Option<&'a str>,
    gene_value: Option<&'a str>,
    transcript_value: Option<&'a str>,
}

/// None for comments / empty lines
fn parse_line<'a>(line: &'a str, config: &RestrictConfig) -> Result<Option<ParsedLine<'a>>> {
    let line = line.trim_end_matches(['\n', '\r']);
    if line.is_empty() || line.starts_with('#') {
        return Ok(None);
    }
    let attributes = line
        .split('\t')
        .nth(8)
        .context("Line has fewer than 9 tab separated columns")?;
    let attributes = parse_attributes(attributes)?;
    let get = |key: &str| {
        attributes
            .iter()
            .find(|(k, _)| *k == key)
            .map(|(_, v)| *v)
    };
    Ok(Some(ParsedLine {
        gene_id: get("gene_id").context("Line has no gene_id attribute (required in GTF)")?,
        transcript_id: get("transcript_id"),
        gene_value: get(&config.gene_attribute),
        transcript_value: get(&config.transcript_attribute),
    }))
}

fn for_each_line(path: &Path, mut f: impl FnMut(usize, &[u8], &str) -> Result<()>) -> Result<()> {
    let (reader, _format) = niffler::send::from_path(path)
        .with_context(|| format!("Failed to open {}", path.display()))?;
    let mut reader = BufReader::new(reader);
    let mut buf = Vec::new();
    let mut line_no = 0;
    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .with_context(|| format!("Failed to read {}", path.display()))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let line = std::str::from_utf8(&buf)
            .with_context(|| format!("{}:{line_no}: not valid UTF-8", path.display()))?;
        f(line_no, &buf, line).with_context(|| format!("{}:{line_no}", path.display()))?;
    }
    Ok(())
}

#[derive(Default)]
struct GeneInfo {
    value: Option<String>,
    // transcript_id -> is coding
    transcripts: HashMap<String, bool>,
}

pub fn restrict(config: &RestrictConfig) -> Result<RestrictStats> {
    // pass 1: collect gene and transcript annotations
    let mut genes: HashMap<String, GeneInfo> = HashMap::new();
    let mut transcript_to_gene: HashMap<String, String> = HashMap::new();
    let mut stats = RestrictStats::default();
    for_each_line(&config.input, |_line_no, _raw, line| {
        stats.lines_in += 1;
        let Some(parsed) = parse_line(line, config)? else {
            return Ok(());
        };
        let gene = genes.entry(parsed.gene_id.to_string()).or_default();
        if let Some(v) = parsed.gene_value {
            match &gene.value {
                None => gene.value = Some(v.to_string()),
                Some(existing) if existing != v => bail!(
                    "Gene {} has conflicting {} values: '{}' and '{}'",
                    parsed.gene_id,
                    config.gene_attribute,
                    existing,
                    v
                ),
                Some(_) => {}
            }
        }
        if let Some(transcript_id) = parsed.transcript_id {
            let transcript_value = parsed.transcript_value.with_context(|| {
                format!(
                    "Transcript {transcript_id} line has no {} attribute",
                    config.transcript_attribute
                )
            })?;
            let is_coding = config.is_coding(transcript_value);
            match gene.transcripts.get(transcript_id) {
                None => {
                    gene.transcripts.insert(transcript_id.to_string(), is_coding);
                }
                Some(existing) if *existing != is_coding => bail!(
                    "Transcript {transcript_id} has conflicting {} values",
                    config.transcript_attribute
                ),
                Some(_) => {}
            }
            match transcript_to_gene.get(transcript_id) {
                None => {
                    transcript_to_gene.insert(transcript_id.to_string(), parsed.gene_id.to_string());
                }
                Some(g) if g != parsed.gene_id => bail!(
                    "Transcript {transcript_id} belongs to two genes: {g} and {}",
                    parsed.gene_id
                ),
                Some(_) => {}
            }
        }
        Ok(())
    })?;

    // decide per gene
    let mut missing_value: Vec<&str> = genes
        .iter()
        .filter(|(_, g)| g.value.is_none())
        .map(|(id, _)| id.as_str())
        .collect();
    if !missing_value.is_empty() {
        missing_value.sort();
        bail!(
            "{} genes have no {} attribute on any line, e.g. {}",
            missing_value.len(),
            config.gene_attribute,
            missing_value.iter().take(10).cloned().collect::<Vec<_>>().join(", ")
        );
    }
    let coding_genes: HashSet<&str> = genes
        .iter()
        .filter(|(_, g)| g.value.as_deref().is_some_and(|v| config.is_coding(v)))
        .map(|(id, _)| id.as_str())
        .collect();
    stats.coding_genes = coding_genes.len();
    let mut without_coding: Vec<&str> = coding_genes
        .iter()
        .filter(|id| !genes[**id].transcripts.values().any(|c| *c))
        .cloned()
        .collect();
    without_coding.sort();
    stats.genes_without_coding_transcripts = without_coding.len();
    if !without_coding.is_empty()
        && config.genes_without_coding_transcripts == GenesWithoutCodingTranscripts::Fail
    {
        bail!(
            "{} genes with {} {} have no transcript with {} {}: {}{}\n\
             Decide what to do with them with --genes-without-coding-transcripts keep|drop",
            without_coding.len(),
            config.gene_attribute,
            config.values_for_display(),
            config.transcript_attribute,
            config.values_for_display(),
            without_coding.iter().take(20).cloned().collect::<Vec<_>>().join(", "),
            if without_coding.len() > 20 { ", ..." } else { "" }
        );
    }
    let without_coding: HashSet<&str> = without_coding.into_iter().collect();
    for id in coding_genes.iter() {
        if !without_coding.contains(id) {
            stats.transcripts_removed += genes[*id].transcripts.values().filter(|c| !**c).count();
        }
    }

    // pass 2: write
    let format = match config.output.extension().and_then(|x| x.to_str()) {
        Some("gz") => niffler::send::compression::Format::Gzip,
        Some("zst") => niffler::send::compression::Format::Zstd,
        _ => niffler::send::compression::Format::No,
    };
    let mut writer = niffler::send::to_path(&config.output, format, niffler::Level::Six)
        .with_context(|| format!("Failed to create {}", config.output.display()))?;
    for_each_line(&config.input, |_line_no, raw, line| {
        let keep = match parse_line(line, config)? {
            None => true,
            Some(parsed) => {
                if !coding_genes.contains(parsed.gene_id) {
                    true
                } else if without_coding.contains(parsed.gene_id) {
                    match config.genes_without_coding_transcripts {
                        GenesWithoutCodingTranscripts::Keep => true,
                        GenesWithoutCodingTranscripts::Drop => false,
                        GenesWithoutCodingTranscripts::Fail => unreachable!(),
                    }
                } else {
                    match parsed.transcript_id {
                        None => true, // gene line
                        Some(_) => parsed.transcript_value.is_some_and(|v| config.is_coding(v)),
                    }
                }
            }
        };
        if keep {
            writer.write_all(raw)?;
            stats.lines_out += 1;
        }
        Ok(())
    })?;
    writer.flush()?;
    Ok(stats)
}

pub fn run(args: &[String]) -> Result<RestrictStats> {
    let config = parse_args(args)?;
    if config.input == config.output {
        bail!("--input and --output must differ");
    }
    restrict(&config)
}

#[cfg(test)]
mod test {
    use super::parse_attributes;

    #[test]
    fn test_parse_attributes() {
        assert_eq!(
            parse_attributes(r#"gene_id "G1"; transcript_id "T1"; exon_number 3; tag "a;b";"#)
                .unwrap(),
            vec![
                ("gene_id", "G1"),
                ("transcript_id", "T1"),
                ("exon_number", "3"),
                ("tag", "a;b")
            ]
        );
        assert_eq!(
            parse_attributes(r#"gene_id "G1""#).unwrap(),
            vec![("gene_id", "G1")]
        );
        assert!(parse_attributes("ID=gene:G1;Parent=x").is_err());
        assert!(parse_attributes(r#"gene_id "G1"#).is_err());
        assert!(parse_attributes(r#"gene_id; x "y""#).is_err());
    }
}
