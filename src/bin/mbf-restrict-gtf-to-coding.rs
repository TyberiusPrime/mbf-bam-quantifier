//! Restrict coding genes in a GTF to their coding transcripts.
//! See mbf_bam_quantifier::gtf_restrict.

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|x| x == "--help") || args.is_empty() {
        eprint!("{}", mbf_bam_quantifier::gtf_restrict::USAGE);
        std::process::exit(if args.is_empty() { 1 } else { 0 });
    }
    if args.iter().any(|x| x == "--version") {
        println!("{}", env!("CARGO_PKG_VERSION"));
        std::process::exit(0);
    }
    match mbf_bam_quantifier::gtf_restrict::run(&args) {
        Ok(stats) => {
            eprintln!(
                "lines in: {}\nlines out: {}\ncoding genes: {}\nnon-coding transcripts of coding genes removed: {}\ncoding genes without coding transcripts: {}",
                stats.lines_in,
                stats.lines_out,
                stats.coding_genes,
                stats.transcripts_removed,
                stats.genes_without_coding_transcripts
            );
        }
        Err(e) => {
            eprintln!("Error: {e:?}");
            std::process::exit(1);
        }
    }
}
