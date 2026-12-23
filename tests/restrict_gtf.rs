use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const EXE: &str = env!("CARGO_BIN_EXE_mbf-restrict-gtf-to-coding");

// Ensembl style attributes.
// PC1: protein coding gene, one coding transcript (T1), one retained intron (T2).
// PC2: protein coding gene, but no coding transcript.
// LNC1: lncRNA gene - must never be touched, even though T5 is not 'protein_coding'.
const HEADER: &str = "#!genome-build GRCh38.p14\n";
const PC1_GENE: &str = "1\tensembl\tgene\t100\t900\t.\t+\t.\tgene_id \"PC1\"; gene_name \"a;b\"; gene_biotype \"protein_coding\";\n";
const PC1_T1: &str = "1\tensembl\ttranscript\t100\t900\t.\t+\t.\tgene_id \"PC1\"; transcript_id \"T1\"; gene_biotype \"protein_coding\"; transcript_biotype \"protein_coding\";\n\
1\tensembl\texon\t100\t200\t.\t+\t.\tgene_id \"PC1\"; transcript_id \"T1\"; exon_number \"1\"; gene_biotype \"protein_coding\"; transcript_biotype \"protein_coding\";\n\
1\tensembl\tCDS\t150\t200\t.\t+\t0\tgene_id \"PC1\"; transcript_id \"T1\"; exon_number \"1\"; gene_biotype \"protein_coding\"; transcript_biotype \"protein_coding\";\n\
1\tensembl\texon\t800\t900\t.\t+\t.\tgene_id \"PC1\"; transcript_id \"T1\"; exon_number \"2\"; gene_biotype \"protein_coding\"; transcript_biotype \"protein_coding\";\n";
const PC1_T2: &str = "1\tensembl\ttranscript\t100\t600\t.\t+\t.\tgene_id \"PC1\"; transcript_id \"T2\"; gene_biotype \"protein_coding\"; transcript_biotype \"retained_intron\";\n\
1\tensembl\texon\t100\t600\t.\t+\t.\tgene_id \"PC1\"; transcript_id \"T2\"; exon_number \"1\"; gene_biotype \"protein_coding\"; transcript_biotype \"retained_intron\";\n";
const PC2: &str = "1\tensembl\tgene\t2000\t2500\t.\t-\t.\tgene_id \"PC2\"; gene_biotype \"protein_coding\";\n\
1\tensembl\ttranscript\t2000\t2500\t.\t-\t.\tgene_id \"PC2\"; transcript_id \"T3\"; gene_biotype \"protein_coding\"; transcript_biotype \"nonsense_mediated_decay\";\n\
1\tensembl\texon\t2000\t2500\t.\t-\t.\tgene_id \"PC2\"; transcript_id \"T3\"; exon_number \"1\"; gene_biotype \"protein_coding\"; transcript_biotype \"nonsense_mediated_decay\";\n";
// windows line ending on the last line, no final newline - must survive byte-for-byte
const LNC1: &str = "2\tensembl\tgene\t50\t300\t.\t+\t.\tgene_id \"LNC1\"; gene_biotype \"lncRNA\";\n\
2\tensembl\texon\t50\t300\t.\t+\t.\tgene_id \"LNC1\"; transcript_id \"T5\"; gene_biotype \"lncRNA\"; transcript_biotype \"lncRNA\";\r\n\
2\tensembl\texon\t400\t500\t.\t+\t.\tgene_id \"LNC1\"; transcript_id \"T5\"; gene_biotype \"lncRNA\"; transcript_biotype \"lncRNA\";";

fn input_gtf() -> String {
    // T2 interleaved with T1, to make sure we don't rely on line order
    format!("{HEADER}{PC1_GENE}{PC1_T2}{PC1_T1}{PC2}{LNC1}")
}

fn run(dir: &Path, input: &str, extra: &[&str]) -> (Output, PathBuf) {
    let in_path = dir.join(input);
    let out_path = dir.join(if input.ends_with(".gz") { "out.gtf.gz" } else { "out.gtf" });
    let mut cmd = Command::new(EXE);
    cmd.arg("--input")
        .arg(&in_path)
        .arg("--output")
        .arg(&out_path)
        .args([
            "--gene-attribute",
            "gene_biotype",
            "--transcript-attribute",
            "transcript_biotype",
            "--value",
            "protein_coding",
        ])
        .args(extra);
    (cmd.output().unwrap(), out_path)
}

fn setup(content: &str) -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("in.gtf"), content).unwrap();
    dir
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).to_string()
}

#[test]
fn default_fails_on_coding_gene_without_coding_transcript() {
    let dir = setup(&input_gtf());
    let (out, _) = run(dir.path(), "in.gtf", &[]);
    assert!(!out.status.success());
    let err = stderr(&out);
    assert!(err.contains("PC2"), "{err}");
    assert!(err.contains("--genes-without-coding-transcripts keep|drop"), "{err}");
    assert!(!err.contains("PC1"), "{err}");
}

#[test]
fn explicit_fail_mode() {
    let dir = setup(&input_gtf());
    let (out, _) = run(dir.path(), "in.gtf", &["--genes-without-coding-transcripts", "fail"]);
    assert!(!out.status.success());
    assert!(stderr(&out).contains("PC2"));
}

#[test]
fn keep_mode() {
    let dir = setup(&input_gtf());
    let (out, out_path) = run(dir.path(), "in.gtf", &["--genes-without-coding-transcripts", "keep"]);
    assert!(out.status.success(), "{}", stderr(&out));
    let actual = std::fs::read_to_string(out_path).unwrap();
    assert_eq!(actual, format!("{HEADER}{PC1_GENE}{PC1_T1}{PC2}{LNC1}"));
    let err = stderr(&out);
    assert!(err.contains("non-coding transcripts of coding genes removed: 1"), "{err}");
    assert!(err.contains("coding genes without coding transcripts: 1"), "{err}");
}

#[test]
fn drop_mode() {
    let dir = setup(&input_gtf());
    let (out, out_path) = run(dir.path(), "in.gtf", &["--genes-without-coding-transcripts", "drop"]);
    assert!(out.status.success(), "{}", stderr(&out));
    let actual = std::fs::read_to_string(out_path).unwrap();
    assert_eq!(actual, format!("{HEADER}{PC1_GENE}{PC1_T1}{LNC1}"));
}

#[test]
fn gencode_attribute_names() {
    let gtf = input_gtf()
        .replace("gene_biotype", "gene_type")
        .replace("transcript_biotype", "transcript_type");
    let dir = setup(&gtf);
    let out_path = dir.path().join("out.gtf");
    let out = Command::new(EXE)
        .arg("--input")
        .arg(dir.path().join("in.gtf"))
        .arg("--output")
        .arg(&out_path)
        .args([
            "--gene-attribute",
            "gene_type",
            "--transcript-attribute",
            "transcript_type",
            "--value",
            "protein_coding",
            "--genes-without-coding-transcripts",
            "drop",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", stderr(&out));
    let expected = format!("{HEADER}{PC1_GENE}{PC1_T1}{LNC1}")
        .replace("gene_biotype", "gene_type")
        .replace("transcript_biotype", "transcript_type");
    assert_eq!(std::fs::read_to_string(out_path).unwrap(), expected);
}

#[test]
fn gzip_in_and_out() {
    let dir = tempfile::tempdir().unwrap();
    {
        let f = std::fs::File::create(dir.path().join("in.gtf.gz")).unwrap();
        let mut w = flate2::write::GzEncoder::new(f, flate2::Compression::default());
        w.write_all(input_gtf().as_bytes()).unwrap();
        w.finish().unwrap();
    }
    let (out, out_path) = run(dir.path(), "in.gtf.gz", &["--genes-without-coding-transcripts", "drop"]);
    assert!(out.status.success(), "{}", stderr(&out));
    let mut actual = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(out_path).unwrap())
        .read_to_string(&mut actual)
        .unwrap();
    assert_eq!(actual, format!("{HEADER}{PC1_GENE}{PC1_T1}{LNC1}"));
}

#[test]
fn missing_transcript_attribute_is_an_error() {
    let gtf = input_gtf().replacen("transcript_biotype \"retained_intron\";", "", 1);
    let dir = setup(&gtf);
    let (out, _) = run(dir.path(), "in.gtf", &["--genes-without-coding-transcripts", "keep"]);
    assert!(!out.status.success());
    let err = stderr(&out);
    assert!(err.contains("T2") && err.contains("transcript_biotype"), "{err}");
}

#[test]
fn missing_gene_attribute_is_an_error() {
    let gtf = input_gtf().replace("gene_biotype \"lncRNA\";", "");
    let dir = setup(&gtf);
    let (out, _) = run(dir.path(), "in.gtf", &["--genes-without-coding-transcripts", "keep"]);
    assert!(!out.status.success());
    let err = stderr(&out);
    assert!(err.contains("LNC1") && err.contains("gene_biotype"), "{err}");
}

#[test]
fn gff3_is_rejected() {
    let dir = setup("1\tensembl\texon\t1\t10\t.\t+\t.\tParent=transcript:T1;ID=exon1\n");
    let (out, _) = run(dir.path(), "in.gtf", &["--genes-without-coding-transcripts", "keep"]);
    assert!(!out.status.success());
    assert!(stderr(&out).contains("Only GTF is supported"), "{}", stderr(&out));
}

#[test]
fn required_arguments() {
    let dir = setup(&input_gtf());
    let out = Command::new(EXE)
        .arg("--input")
        .arg(dir.path().join("in.gtf"))
        .arg("--output")
        .arg(dir.path().join("out.gtf"))
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(stderr(&out).contains("--gene-attribute"), "{}", stderr(&out));
}

fn run_with_values(dir: &Path, values: &[&str], extra: &[&str]) -> (Output, PathBuf) {
    let out_path = dir.join("out.gtf");
    let mut cmd = Command::new(EXE);
    cmd.arg("--input")
        .arg(dir.join("in.gtf"))
        .arg("--output")
        .arg(&out_path)
        .args([
            "--gene-attribute",
            "gene_biotype",
            "--transcript-attribute",
            "transcript_biotype",
        ]);
    for v in values {
        cmd.args(["--value", v]);
    }
    (cmd.args(extra).output().unwrap(), out_path)
}

/// T2 (in coding gene PC1) and T3 (only transcript of PC2) become protein_coding_LoF
fn input_gtf_with_lof() -> String {
    input_gtf()
        .replace("transcript_biotype \"retained_intron\"", "transcript_biotype \"protein_coding_LoF\"")
        .replace(
            "transcript_biotype \"nonsense_mediated_decay\"",
            "transcript_biotype \"protein_coding_LoF\"",
        )
}

#[test]
fn several_values() {
    let dir = setup(&input_gtf_with_lof());
    // LoF counts as coding: nothing to remove, and PC2 now has a coding transcript,
    // so the default 'fail' mode has nothing to complain about.
    let (out, out_path) = run_with_values(dir.path(), &["protein_coding", "protein_coding_LoF"], &[]);
    assert!(out.status.success(), "{}", stderr(&out));
    assert_eq!(std::fs::read_to_string(out_path).unwrap(), input_gtf_with_lof());
    let err = stderr(&out);
    assert!(err.contains("non-coding transcripts of coding genes removed: 0"), "{err}");
    assert!(err.contains("coding genes without coding transcripts: 0"), "{err}");
}

#[test]
fn single_value_does_not_match_lof() {
    let dir = setup(&input_gtf_with_lof());
    let (out, _) = run_with_values(dir.path(), &["protein_coding"], &[]);
    assert!(!out.status.success());
    let err = stderr(&out);
    assert!(err.contains("PC2"), "{err}");

    let (out, out_path) = run_with_values(
        dir.path(),
        &["protein_coding"],
        &["--genes-without-coding-transcripts", "drop"],
    );
    assert!(out.status.success(), "{}", stderr(&out));
    assert_eq!(
        std::fs::read_to_string(out_path).unwrap(),
        format!("{HEADER}{PC1_GENE}{PC1_T1}{LNC1}")
    );
}

#[test]
fn several_values_in_error_message() {
    let dir = setup(&input_gtf());
    let (out, _) = run_with_values(dir.path(), &["protein_coding", "protein_coding_LoF"], &[]);
    assert!(!out.status.success());
    let err = stderr(&out);
    assert!(err.contains("'protein_coding' or 'protein_coding_LoF'"), "{err}");
}

#[test]
fn duplicate_value_is_an_error() {
    let dir = setup(&input_gtf());
    let (out, _) = run_with_values(dir.path(), &["protein_coding", "protein_coding"], &[]);
    assert!(!out.status.success());
    assert!(stderr(&out).contains("--value 'protein_coding' given more than once"), "{}", stderr(&out));
}

#[test]
fn value_is_required() {
    let dir = setup(&input_gtf());
    let (out, _) = run_with_values(dir.path(), &[], &[]);
    assert!(!out.status.success());
    assert!(stderr(&out).contains("Missing required argument --value"), "{}", stderr(&out));
}
