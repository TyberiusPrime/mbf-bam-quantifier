use bstr::BString;
use ex::Wrapper;
use log::info;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use string_interner::symbol::SymbolU32;
use string_interner::{StringInterner, Symbol};
mod chunked_genome;

use crate::bam_ext::BamRecordExtensions;
use crate::barcodes::CellBarcodes;
use crate::config::MatchDirection;
use crate::deduplication::{AcceptReadResult, DedupPerBucket, DeduplicationBucket};
use crate::extractors::Extractors;
use crate::filters::ReadFilter;
use crate::gtf::Strand;
use anyhow::{Context, Result, bail};
use bio::data_structures::interval_tree::IntervalTree;
use chunked_genome::{Chunk, ChunkedGenome};
use itertools::{Itertools, izip};
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use rust_htslib::bam::ext::BamRecordExtensions as RustHtsLibBamExtensions;
use rust_htslib::bam::{self, Read as ReadTrait};

use crate::gtf::GTFEntrys;
pub type OurTree = IntervalTree<u32, (u32, Strand)>;

pub type OurInterner = StringInterner<string_interner::backend::StringBackend>;

fn cantor_pair(a: usize, b: usize) -> usize {
    (a + b) * (a + b + 1) / 2 + b
}
pub fn build_trees_from_gtf(
    id_attribute: &str,
    gtf_entries: &GTFEntrys,
) -> Result<HashMap<String, (OurTree, Vec<String>)>> {
    let mut trees: HashMap<u32, OurTree> = HashMap::new();
    let mut gene_nos_by_chr = HashMap::new();
    for (seq_name_cat_id, gene_id, start, end, strand) in izip!(
        gtf_entries.seqname.values.iter(),
        gtf_entries
            .vec_attributes
            .get(id_attribute)
            .context("Missing id attribute")?
            .iter(),
        gtf_entries.start.iter(),
        gtf_entries.end.iter(),
        gtf_entries.strand.iter(),
    ) {
        let (gene_nos, genes_in_order) = gene_nos_by_chr
            .entry(*seq_name_cat_id)
            .or_insert_with(|| (HashMap::new(), Vec::new()));
        let gene_no = gene_nos.entry(gene_id).or_insert_with(|| {
            genes_in_order.push(gene_id.clone());
            genes_in_order.len() - 1
        });

        let tree = trees.entry(*seq_name_cat_id).or_default();
        let start: u32 = (*start)
            .try_into()
            .context("Start value is not a valid u64")?;
        let end: u32 = (*end).try_into().context("End value is not a valid u64")?;

        tree.insert(
            start..end, //these are already 0-based
            (*gene_no as u32, *strand),
        )
    }
    let res: Result<HashMap<String, _>> = trees
        .into_iter()
        .map(|(seq_name_cat_id, tree)| {
            let seq_name = gtf_entries.seqname.cat_from_value(seq_name_cat_id);
            let gene_nos = gene_nos_by_chr
                .remove(&seq_name_cat_id)
                .context("Missing gene numbers for sequence name")?;
            Ok((seq_name, (tree, gene_nos.1)))
        })
        .collect();

    res
}

//first merge intervals by id_attribute, minmaxing start/stop, then build the tree
pub fn build_trees_from_gtf_merged(
    id_attribute: &str,
    gtf_entries: &GTFEntrys,
) -> Result<HashMap<String, (OurTree, Vec<String>)>> {
    let mut intervals: HashMap<u32, HashMap<String, (u32, u32)>> = HashMap::new();

    for (seq_name_cat_id, gene_id, start, end) in izip!(
        gtf_entries.seqname.values.iter(),
        gtf_entries
            .vec_attributes
            .get(id_attribute)
            .context("Missing id attribute")?
            .iter(),
        gtf_entries.start.iter(),
        gtf_entries.end.iter(),
    ) {
        let by_chr_interval = intervals.entry(*seq_name_cat_id).or_default();
        let start: u32 = (*start)
            .try_into()
            .context("Start value is not a valid u32")?;
        let end: u32 = (*end)
            .try_into()
            .context("Start value is not a valid u32")?;

        match by_chr_interval.entry(gene_id.to_string()) {
            std::collections::hash_map::Entry::Occupied(mut e) => {
                let last = *e.get();
                let new = ((start).min(last.0), (end).max(last.1));
                *e.get_mut() = new;
            }
            std::collections::hash_map::Entry::Vacant(e) => {
                e.insert((start, end));
            }
        }
    }

    let mut res = HashMap::new();
    for (seq_name_cat_id, intervals) in intervals.iter() {
        let seq_name = gtf_entries.seqname.cat_from_value(*seq_name_cat_id);
        let mut tree = OurTree::new();
        for (start, stop) in intervals.values() {
            tree.insert(*start..*stop, (0, Strand::Unstranded));
        }
        res.insert(seq_name, (tree, vec!["ignored".to_string()]));
    }
    Ok(res)
}

#[derive(Debug, Clone)]
pub struct DuplicateReadInfo {
    pub corrected_position: i32, // clipping corrected position. Samspec is limited to 0..2^31-1,
}

#[derive(Debug, Clone)]
pub enum AnnotatedRead {
    Filtered,
    //FilteredInQuant, might want to do this for strategy.multi_region hits?
    NotInRegion,
    Counted(Box<AnnotatedReadInfo>), // Box, otherwise this is as large as AnnotatedReadInfo for each
    // entry.
    ExactUmiDuplicate(Box<DuplicateReadInfo>),
    ApproximateUmiDuplicate(Box<DuplicateReadInfo>),
    NoBarcode,
    NoUMI,
    BarcodeNotInWhitelist(Vec<u8>),
    RemovedByExternalUmiTreshold,
}

impl AnnotatedRead {
    pub fn new_exact_duplicate(corrected_position: i32) -> Self {
        AnnotatedRead::ExactUmiDuplicate(Box::new(DuplicateReadInfo { corrected_position }))
    }

    pub fn new_approximate_duplicate(corrected_position: i32) -> Self {
        AnnotatedRead::ApproximateUmiDuplicate(Box::new(DuplicateReadInfo { corrected_position }))
    }
}

#[derive(Debug, Clone)]
pub struct Hits {
    pub correct: Vec<string_interner::symbol::SymbolU32>,
    pub reverse: Vec<string_interner::symbol::SymbolU32>,
}

#[derive(Debug, Clone)]
pub struct AnnotatedReadInfo {
    pub corrected_position: i32, // clipping corrected position. Samspec is limited to 0..2^31-1,
    pub hits: Hits,
    pub umi: Option<BString>,     // Optional: What's it's UMI. 24 bytes
    pub barcode: Option<BString>, // Optional: What's it's cell-barcode 24 bytes
    pub mapping_priority: (u8, u8),
    pub reverse: bool,
    pub covered_bases: Option<Vec<i32>>, // for PerChunk::Coverage. is_reverse,
                                         // reference_positions
}

pub enum ReadToGeneMatcher {
    TreeMatcher(TreeMatcher),
    TagMatcher(TagMatcher),
    ReferenceMatcher(ReferenceMatcher),
}

impl ReadToGeneMatcher {
    fn generate_chunks(&self, bam: rust_htslib::bam::IndexedReader) -> Result<Vec<Chunk>> {
        match self {
            ReadToGeneMatcher::TreeMatcher(matcher) => matcher.generate_chunks(bam),
            ReadToGeneMatcher::TagMatcher(matcher) => matcher.generate_chunks(bam),
            ReadToGeneMatcher::ReferenceMatcher(matcher) => matcher.generate_chunks(bam),
        }
    }

    fn hits(
        &self,
        chunk: &Chunk,
        read: &rust_htslib::bam::record::Record,
        interner: &mut OurInterner,
    ) -> Result<(
        Vec<string_interner::symbol::SymbolU32>,
        Vec<string_interner::symbol::SymbolU32>,
    )> {
        match self {
            ReadToGeneMatcher::TreeMatcher(matcher) => matcher.hits(chunk, read, interner),
            ReadToGeneMatcher::TagMatcher(matcher) => matcher.hits(chunk, read, interner),
            ReadToGeneMatcher::ReferenceMatcher(matcher) => matcher.hits(chunk, read, interner),
        }
    }
}

pub enum CounterPerChunk {
    NoCount,
    PerRegion {
        counter: HashMap<string_interner::symbol::SymbolU32, (usize, usize)>,
        stat_counter: HashMap<String, usize>,
    },
    SingleCell {
        stat_counter: HashMap<String, usize>,
        counter: BTreeMap<(string_interner::symbol::SymbolU32, Vec<u8>), usize>,
    },
    StartPositions {
        counter: HashMap<(string_interner::symbol::SymbolU32, i32), (usize, usize)>,
        stat_counter: HashMap<String, usize>,
    },
    Coverage {
        counter: HashMap<(string_interner::symbol::SymbolU32, i32), (usize, usize)>,
        stat_counter: HashMap<String, usize>,
    },
}

impl CounterPerChunk {
    fn count_reads(
        &mut self,
        chunk: &Chunk,
        interner: &mut OurInterner,
        annotated_reads: &Vec<(AnnotatedRead, usize)>,
    ) -> Result<()> {
        match self {
            CounterPerChunk::NoCount => {
                return Ok(());
            }
            CounterPerChunk::PerRegion {
                counter,
                stat_counter,
                ..
            } => {
                for (read, _org_index) in annotated_reads {
                    let count_as = match read {
                        AnnotatedRead::Counted(info) => {
                            let hits = &info.hits;
                            for gene in &hits.correct {
                                let entry = counter.entry(*gene).or_insert((0, 0));
                                entry.0 = entry.0.saturating_add(1)
                            }
                            for gene in &hits.reverse {
                                let entry = counter.entry(*gene).or_insert((0, 0));
                                entry.1 = entry.1.saturating_add(1)
                            }
                            match (hits.correct.is_empty(), hits.reverse.is_empty()) {
                                (true, true) => "outside",
                                (false, true) => "correct",
                                (true, false) => "reverse",
                                (false, false) => "ambiguous",
                            }
                        }
                        AnnotatedRead::Filtered => "filtered",
                        AnnotatedRead::NotInRegion => {
                            //these are 'accidential overfetches'
                            "overfetch"
                        }
                        AnnotatedRead::ExactUmiDuplicate(_) => "exact_umi_duplicate",
                        AnnotatedRead::ApproximateUmiDuplicate(_) => "approximate_umi_duplicate",
                        AnnotatedRead::NoBarcode => "no_barcode",

                        AnnotatedRead::NoUMI => "no_umi",
                        AnnotatedRead::BarcodeNotInWhitelist(_) => "barcode_not_in_allowlist",
                        AnnotatedRead::RemovedByExternalUmiTreshold => "removed_by_umi_threshold",
                    };
                    if count_as != "overfetch" {
                        //todo: preinsert values
                        *stat_counter.entry(count_as.to_string()).or_default() += 1;
                    }
                }
            }
            CounterPerChunk::SingleCell {
                stat_counter,
                counter,
            } => {
                //we want a consistent output order
                for (read, _org_index) in annotated_reads {
                    let count_as = match read {
                        AnnotatedRead::Counted(info) => {
                            let barcode = info.barcode.as_ref().expect("no barcode? bug");
                            let hits = &info.hits;
                            for gene in &hits.correct {
                                counter
                                    .entry((*gene, barcode.to_vec().into()))
                                    .and_modify(|e| *e += 1)
                                    .or_insert(1);
                            }
                            match (hits.correct.is_empty(), hits.reverse.is_empty()) {
                                (true, true) => "outside",
                                (false, true) => "correct",
                                (true, false) => "reverse",
                                (false, false) => "ambiguous",
                            }
                        }
                        AnnotatedRead::Filtered => "filtered",
                        AnnotatedRead::NotInRegion =>
                        //these are 'accidential overfetches'
                        {
                            "overfetch"
                        }

                        AnnotatedRead::ExactUmiDuplicate(_) => "exact_umi_duplicate",
                        AnnotatedRead::ApproximateUmiDuplicate(_) => "approximate_umi_duplicate",

                        AnnotatedRead::NoBarcode => "no_barcode",

                        AnnotatedRead::NoUMI => "no_umi",
                        AnnotatedRead::BarcodeNotInWhitelist(_) => "barcode_not_in_allowlist",
                        AnnotatedRead::RemovedByExternalUmiTreshold => "removed_by_umi_threshold",
                    };
                    if count_as != "overfetch" {
                        //todo: preinsert values
                        *stat_counter.entry(count_as.to_string()).or_default() += 1;
                    }
                }
            }

            CounterPerChunk::StartPositions {
                counter,
                stat_counter,
                ..
            } => {
                for (read, _org_index) in annotated_reads {
                    let count_as = match read {
                        AnnotatedRead::Counted(info) => {
                            let hits = &info.hits;
                            let pos = info.corrected_position;
                            if !hits.correct.is_empty() || !hits.reverse.is_empty() {
                                //otherwise it's outside of a region.
                                let key = &chunk.chr;
                                let entry = counter
                                    .entry((interner.get_or_intern(key), pos))
                                    .or_insert((0, 0));
                                if info.reverse {
                                    entry.1 = entry.1.saturating_add(1);
                                    "reverse"
                                } else {
                                    entry.0 = entry.0.saturating_add(1);
                                    "forward"
                                }
                            } else {
                                "outside"
                            }
                        }
                        AnnotatedRead::Filtered => "filtered",
                        AnnotatedRead::NotInRegion => {
                            //these are 'accidential overfetches'
                            "overfetch"
                        }
                        AnnotatedRead::ExactUmiDuplicate(_) => "exact_umi_duplicate",
                        AnnotatedRead::ApproximateUmiDuplicate(_) => "approximate_umi_duplicate",
                        AnnotatedRead::NoBarcode => "no_barcode",

                        AnnotatedRead::NoUMI => "no_umi",
                        AnnotatedRead::BarcodeNotInWhitelist(_) => "barcode_not_in_allowlist",
                        AnnotatedRead::RemovedByExternalUmiTreshold => "removed_by_umi_threshold",
                    };
                    if count_as != "overfetch" {
                        //todo: preinsert values
                        *stat_counter.entry(count_as.to_string()).or_default() += 1;
                    }
                }
            }
            CounterPerChunk::Coverage {
                counter,
                stat_counter,
                ..
            } => {
                for (read, _org_index) in annotated_reads {
                    let count_as = match read {
                        AnnotatedRead::Counted(info) => {
                            let reference = interner.get_or_intern(&chunk.chr);
                            let positions = info.covered_bases.as_ref().unwrap();
                            let reverse = info.reverse;
                            for position in positions {
                                let entry = counter.entry((reference, *position)).or_insert((0, 0));
                                if reverse {
                                    entry.1 = entry.1.saturating_add(1)
                                } else {
                                    entry.0 = entry.0.saturating_add(1)
                                }
                            }
                            if reverse { "reverse" } else { "forward" }
                        }
                        AnnotatedRead::Filtered => "filtered",
                        AnnotatedRead::NotInRegion => {
                            //these are 'accidential overfetches'
                            "overfetch"
                        }
                        AnnotatedRead::ExactUmiDuplicate(_) => "exact_umi_duplicate",
                        AnnotatedRead::ApproximateUmiDuplicate(_) => "approximate_umi_duplicate",
                        AnnotatedRead::NoBarcode => "no_barcode",

                        AnnotatedRead::NoUMI => "no_umi",
                        AnnotatedRead::BarcodeNotInWhitelist(_) => "barcode_not_in_allowlist",
                        AnnotatedRead::RemovedByExternalUmiTreshold => "removed_by_umi_threshold",
                    };
                    if count_as != "overfetch" {
                        //todo: preinsert values
                        *stat_counter.entry(count_as.to_string()).or_default() += 1;
                    }
                }
            }
        }
        Ok(())
    }
}

#[derive(Debug)]
pub enum Output {
    NoOutput,
    PerRegion {
        output_filename: PathBuf,
        counter: HashMap<String, (usize, usize)>,
        stat_counter: HashMap<String, usize>,
        sorted_keys: Option<Vec<String>>,
        first_column_only: bool,
        id_attribute: String,
    },
    SingleCell {
        output_prefix: PathBuf,
        stat_counter: HashMap<String, usize>,
        features: HashMap<String, usize>,
        barcodes: HashSet<Vec<u8>>,
        matrix_temp_dir: PathBuf,
        entry_count: usize,
    },
    Coverage {
        output_filename: PathBuf,
        counter: HashMap<(String, i32), (usize, usize)>,
        stat_counter: HashMap<String, usize>,
    },
    StartPositions {
        output_filename: PathBuf,
        counter: HashMap<(String, i32), (usize, usize)>,
        stat_counter: HashMap<String, usize>,
    },
}

impl Output {
    pub fn new_no_output() -> Self {
        Output::NoOutput
    }

    pub fn new_per_region(
        output_filename: PathBuf,
        first_column_only: bool,
        sorted_keys: Option<Vec<String>>,
        id_attribute: String,
    ) -> Self {
        //todo: rework the whole stat thing.
        let stat_counter = [
            ("ambiguous", 0),
            ("correct", 0),
            ("reverse", 0),
            ("outside", 0),
            ("exact_umi_duplicate", 0),
            ("approximate_umi_duplicate", 0),
            ("no_barcode", 0),
            ("no_umi", 0),
            ("barcode_not_in_allowlist", 0),
            ("filtered", 0),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();

        Output::PerRegion {
            output_filename,
            counter: HashMap::new(),
            stat_counter,
            sorted_keys,
            first_column_only,
            id_attribute,
        }
    }

    pub fn new_singlecell(
        output_prefix: PathBuf,
        sorted_keys: Option<Vec<String>>,
    ) -> Result<Self> {
        let matrix_temp_dir = output_prefix.join("matrix.mtx.temp");
        if matrix_temp_dir.exists() {
            //remove the whole tree
            ex::fs::remove_dir_all(&matrix_temp_dir)
                .context("Failed to remove existing temp directory")?;
        }
        ex::fs::create_dir_all(&matrix_temp_dir)
            .context("failed to create output directory (or the nested temp dir)")?;

        let mut features = HashMap::new();
        if let Some(sorted_keys) = sorted_keys.as_ref() {
            for key in sorted_keys {
                features.insert(key.clone(), features.len());
            }
        }
        let stat_counter = [
            ("ambiguous", 0),
            ("correct", 0),
            ("reverse", 0),
            ("outside", 0),
            ("exact_umi_duplicate", 0),
            ("approximate_umi_duplicate", 0),
            ("no_barcode", 0),
            ("no_umi", 0),
            ("barcode_not_in_allowlist", 0),
            ("filtered", 0),
            ("removed_by_umi_threshold", 0),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();

        Ok(Output::SingleCell {
            output_prefix,
            stat_counter,
            features,
            barcodes: HashSet::new(),
            matrix_temp_dir,
            entry_count: 0,
        })
    }

    pub fn new_coverage(output_filename: PathBuf) -> Self {
        //todo: rework the whole stat thing.
        let stat_counter = [
            ("forward", 0),
            ("reverse", 0),
            ("exact_umi_duplicate", 0),
            ("approximate_umi_duplicate", 0),
            ("no_barcode", 0),
            ("no_umi", 0),
            ("barcode_not_in_allowlist", 0),
            ("filtered", 0),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();

        Output::Coverage {
            output_filename,
            counter: HashMap::new(),
            stat_counter,
        }
    }

    pub fn new_start_positions(output_filename: PathBuf) -> Self {
        //todo: rework the whole stat thing.
        let stat_counter = [
            ("forward", 0),
            ("reverse", 0),
            ("exact_umi_duplicate", 0),
            ("approximate_umi_duplicate", 0),
            ("no_barcode", 0),
            ("no_umi", 0),
            ("barcode_not_in_allowlist", 0),
            ("filtered", 0),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();

        Output::StartPositions {
            output_filename,
            counter: HashMap::new(),
            stat_counter,
        }
    }

    pub fn per_chunk(&self) -> CounterPerChunk {
        match self {
            Output::NoOutput => CounterPerChunk::NoCount {},
            Output::PerRegion { .. } => CounterPerChunk::PerRegion {
                counter: HashMap::new(),
                stat_counter: HashMap::new(),
            },
            Output::SingleCell { .. } => CounterPerChunk::SingleCell {
                counter: BTreeMap::new(),
                stat_counter: HashMap::new(),
            },
            Output::Coverage { .. } => CounterPerChunk::Coverage {
                counter: HashMap::new(),
                stat_counter: HashMap::new(),
            },
            Output::StartPositions { .. } => CounterPerChunk::StartPositions {
                counter: HashMap::new(),
                stat_counter: HashMap::new(),
            },
        }
    }

    pub fn capture_coverage(&self) -> bool {
        match self {
            Output::Coverage { .. } => true,
            _ => false,
        }
    }

    //the final, we're done with this chunk, push some output
    fn count_reads(
        &mut self,
        chunk: &Chunk,
        interner: &OurInterner,
        output_catcher: CounterPerChunk,
    ) -> Result<()> {
        match self {
            Output::NoOutput => {
                //no output, no counting
                return Ok(());
            }
            Output::PerRegion {
                counter,
                stat_counter,
                ..
            } => {
                if let CounterPerChunk::PerRegion {
                    counter: incoming_counter,
                    stat_counter: incoming_stat_counter,
                } = output_catcher
                {
                    for (k, v) in incoming_counter.iter() {
                        let entry = counter
                            .entry(interner.resolve(*k).unwrap().to_string())
                            .or_insert((0, 0));
                        entry.0 += v.0;
                        entry.1 += v.1;
                    }
                    for (k, v) in incoming_stat_counter {
                        *stat_counter.entry(k.clone()).or_default() += v;
                    }
                } else {
                    unreachable!();
                }
            }
            Output::SingleCell {
                matrix_temp_dir,
                features,
                barcodes,
                stat_counter,
                entry_count,
                ..
            } => {
                //we want a consistent output order

                if let CounterPerChunk::SingleCell {
                    counter: incoming_counter,
                    stat_counter: incoming_stat_counter,
                } = output_catcher
                {
                    for (k, v) in incoming_stat_counter {
                        *stat_counter.entry(k.clone()).or_default() += v;
                    }

                    let mut matrix_handle = BufWriter::new(
                        ex::fs::File::create(matrix_temp_dir.join(chunk.str_id()))?.into_inner(),
                    );

                    //now these genes are fully measured, write them out
                    for ((feature_ref, barcode), value) in incoming_counter.into_iter() {
                        let feature_str = interner.resolve(feature_ref).unwrap();
                        let features_len = features.len();
                        let feature_idx = match features.entry(feature_str.to_string()) {
                            std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                            std::collections::hash_map::Entry::Vacant(e) => {
                                let new_index = features_len;
                                e.insert(new_index);
                                new_index
                            }
                        };
                        barcodes.insert(barcode.clone());
                        *entry_count += 1;
                        matrix_handle
                            .write_all(
                                format!(
                                    "{} {} {}\n",
                                    feature_idx + 1, // MatrixMarket is 1-based
                                    std::str::from_utf8(&barcode).unwrap(),
                                    value
                                )
                                .as_bytes(),
                            )
                            .context("Failed to write to matrix file")?;
                    }
                }
            }
            Output::Coverage {
                counter,
                stat_counter,
                output_filename: _,
            }
            | Output::StartPositions {
                counter,
                stat_counter,
                output_filename: _,
            } => match output_catcher {
                CounterPerChunk::Coverage {
                    counter: incoming_counter,
                    stat_counter: incoming_stat_counter,
                }
                | CounterPerChunk::StartPositions {
                    counter: incoming_counter,
                    stat_counter: incoming_stat_counter,
                } => {
                    for ((ref_symbol, pos), v) in incoming_counter.iter() {
                        let reference = interner.resolve(*ref_symbol).unwrap().to_string();
                        let entry = counter.entry((reference, *pos)).or_insert((0, 0));
                        entry.0 += v.0;
                        entry.1 += v.1;
                    }
                    for (k, v) in incoming_stat_counter {
                        *stat_counter.entry(k.clone()).or_default() += v;
                    }
                }
                _ => unreachable!(),
            },
        }
        Ok(())
    }

    /// all chunks have been collected. produce the final output file
    fn finish(self, chunk_names: &[String], cell_barcodes: Option<&CellBarcodes>) -> Result<()> {
        measure_time::info_time!("Preparing final output");
        match self {
            Output::NoOutput => {
                //no output, no counting
                return Ok(());
            }
            Output::PerRegion {
                output_filename,
                counter,
                stat_counter,
                first_column_only,
                sorted_keys,
                id_attribute,
            } => {
                ex::fs::create_dir_all(output_filename.parent().unwrap())?;
                let sorted_keys = sorted_keys.unwrap_or_else(|| {
                    let mut keys: Vec<_> = counter.keys().map(|x| x.to_string()).collect();
                    keys.sort();
                    keys
                });

                let output_file = ex::fs::File::create(&output_filename)?;
                let mut out_buffer = std::io::BufWriter::new(output_file);
                if first_column_only {
                    out_buffer
                        .write_all(format!("{}\tcount\n", id_attribute).as_bytes())
                        .context("Failed to write header to output file")?;
                    for key in sorted_keys {
                        let count = counter.get(&key).unwrap_or(&(0, 0)).0;
                        out_buffer
                            .write_all(format!("{}\t{}\n", key, count).as_bytes())
                            .context("Failed to write counts to output file")?;
                    }
                } else {
                    out_buffer
                        .write_all(
                            format!("{}\tcount_correct\tcount_reverse\n", id_attribute).as_bytes(),
                        )
                        .context("Failed to write header to output file")?;

                    for key in sorted_keys {
                        let (count_correct, count_reverse) = counter.get(&key).unwrap_or(&(0, 0));
                        out_buffer
                            .write_all(
                                format!("{}\t{}\t{}\n", key, count_correct, count_reverse)
                                    .as_bytes(),
                            )
                            .context("Failed to write counts to output file")?;
                    }
                }

                Self::write_stats(&output_filename, &stat_counter)
                    .context("Failed to write stats file")?;
            }
            Output::SingleCell {
                output_prefix,
                features,
                barcodes,
                matrix_temp_dir,
                entry_count,
                stat_counter,
            } => {
                let features_filename = output_prefix.join("features.tsv");
                let feature_len = features.len();
                let sorted_features = {
                    let mut temp = features
                        .into_iter()
                        .map(|(feature, index)| (index, feature))
                        .collect::<Vec<_>>();
                    temp.sort();
                    temp
                };
                {
                    let mut feature_file =
                        BufWriter::new(ex::fs::File::create(&features_filename)?.into_inner());
                    for (_, feature) in sorted_features {
                        feature_file
                            .write_all(format!("{}\n", feature).as_bytes())
                            .context("Failed to write features to file")?;
                    }
                    drop(feature_file);
                }

                let barcodes_filename = output_prefix.join("barcodes.tsv");
                let barcode_len = barcodes.len();
                let (barcodes, barcode_to_index) = {
                    let mut temp: Vec<_> = barcodes.into_iter().collect();
                    temp.sort();
                    let lookup: HashMap<Vec<u8>, usize> = temp
                        .iter()
                        .enumerate()
                        .map(|(i, b)| (b.clone(), i + 1))
                        .collect();

                    (temp, lookup)
                };
                {
                    let mut barcode_file =
                        BufWriter::new(ex::fs::File::create(&barcodes_filename)?.into_inner());
                    for barcode in barcodes {
                        barcode_file
                            .write_all(
                                format!("{}\n", String::from_utf8_lossy(&barcode)).as_bytes(),
                            )
                            .context("Failed to write barcodes to file")?;
                    }
                    drop(barcode_file);
                }
                //matrix file has a header with nrow, ncols, nentries, so we need to push it into a
                //new file.
                let matrix_filename = output_prefix.join("matrix.mtx");

                let mut matrix_out = ex::fs::File::create(&matrix_filename)?;
                matrix_out.write_all(
                    "%%MatrixMarket matrix coordinate integer general\n%\n".as_bytes(),
                )?;
                matrix_out
                    .write_all(
                        format!("{} {} {}\n", feature_len, barcode_len, entry_count,).as_bytes(),
                    )
                    .context("Failed to write header to matrix file")?;

                let sorted_chunk_names: Vec<_> = chunk_names.iter().sorted().collect();

                for chunk_str_id in sorted_chunk_names {
                    let temp_filename = matrix_temp_dir.join(chunk_str_id);
                    let temp_handle = BufReader::new(
                        ex::fs::File::open(&temp_filename)
                            .context("Failed to open temporary matrix file")?
                            .into_inner(),
                    );
                    for line in temp_handle.lines() {
                        let line =
                            line.context("Failed to read line from temporary matrix file")?;
                        let mut parts = line.split_whitespace();
                        let feature_idx: usize = parts
                            .next()
                            .with_context(|| {
                                format!("Missing feature index in line {line} {temp_filename:?}")
                            })?
                            .parse()
                            .context("Failed to parse feature index")?;
                        let barcode = parts
                            .next()
                            .with_context(|| {
                                format!("Missing barcode in line {line} {temp_filename:?}")
                            })?
                            .as_bytes()
                            .to_vec();
                        let value: f64 = parts
                            .next()
                            .with_context(|| {
                                format!("Missing value in line {line} {temp_filename:?}")
                            })?
                            .parse()
                            .context("Failed to parse value")?;

                        let barcode_index =
                            barcode_to_index.get(&barcode).expect("Barcode not found!?");
                        matrix_out.write_all(
                            format!(
                                "{} {} {}\n",
                                feature_idx, // we already added +1
                                barcode_index,
                                value
                            )
                            .as_bytes(),
                        )?;
                    }
                }

                if matrix_temp_dir.exists() {
                    ex::fs::remove_dir_all(&matrix_temp_dir)
                        .context("Failed to remove temporary matrix directory")?;
                } else {
                    bail!(
                        "Temporary matrix dir did not exist, what did we just copy?: {}",
                        matrix_temp_dir.display()
                    );
                }

                let matrix_stats_filename = Self::write_stats(&matrix_filename, &stat_counter)
                    .context("Failed to write stats file")?;
                if let Some(cell_barcodes) = cell_barcodes
                    && matches!(
                        cell_barcodes.allowlist_mode,
                        crate::barcodes::AllowListMode::PerBarcode
                    )
                {
                    cell_barcodes.correct_mtx_per_barcode(
                        &features_filename,
                        &barcodes_filename,
                        &matrix_filename,
                        &matrix_stats_filename,
                    )?;
                }
            }
            Output::Coverage {
                ref counter,
                ref stat_counter,
                ref output_filename,
            }
            | Output::StartPositions {
                ref counter,
                ref stat_counter,
                ref output_filename,
            } => {
                ex::fs::create_dir_all(output_filename.parent().unwrap())?;
                let sorted_keys = {
                    let mut keys: Vec<_> = counter.keys().map(|x| (x.0.to_string(), x.1)).collect();
                    keys.sort();
                    keys
                };

                let output_file = ex::fs::File::create(&output_filename)?;
                let mut out_buffer = std::io::BufWriter::new(output_file);
                match self {
                    Output::Coverage { .. } => {
                        out_buffer
                            .write_all(b"reference\tposition\tcount_forward\tcount_reverse\n")
                            .context("Failed to write header to output file")?;
                    }
                    Output::StartPositions { .. } => {
                        out_buffer
                            .write_all(b"reference\tstart_position\tcount_correct\tcount_reverse\n")
                            .context("Failed to write header to output file")?;
                    }
                    _ => unreachable!(),
                }
                for key in sorted_keys {
                    let (count_correct, count_reverse) = counter.get(&key).unwrap_or(&(0, 0));
                    out_buffer
                        .write_all(
                            format!(
                                "{}\t{}\t{}\t{}\n",
                                key.0, key.1, count_correct, count_reverse
                            )
                            .as_bytes(),
                        )
                        .context("Failed to write counts to output file")?;
                }

                Self::write_stats(&output_filename, &stat_counter)
                    .context("Failed to write stats file")?;
            }
        }
        Ok(())
    }

    fn write_stats(
        output_filename: &Path,
        stat_counter: &HashMap<String, usize>,
    ) -> Result<PathBuf> {
        let stat_filename = output_filename.with_file_name(format!(
            "{}.stats.tsv",
            output_filename.file_name().unwrap().to_string_lossy()
        ));
        let output_file = ex::fs::File::create(&stat_filename)?;
        let mut out_buffer = std::io::BufWriter::new(output_file);
        out_buffer
            .write_all(b"stat\tcount\n")
            .context("Failed to write header to stats file")?;
        let sorted_keys = stat_counter.keys().sorted();
        for key in sorted_keys {
            out_buffer
                .write_all(format!("{}\t{}\n", key, stat_counter.get(key).unwrap()).as_bytes())
                .context("Failed to write stats to file")?;
        }
        Ok(stat_filename)
    }
}

///per captured position.
///Might be a bam coordinate.
///Might be a reference or Gene
///(which we encode in out-of-chunk coordinates).
struct PerPosition {
    reads_forward: Vec<(AnnotatedRead, usize)>,
    reads_reverse: Vec<(AnnotatedRead, usize)>,
    dedup_storage_forward: crate::deduplication::DedupPerBucket,
    dedup_storage_reverse: crate::deduplication::DedupPerBucket,
}

struct OutputBamInfo {
    output_bam_path: PathBuf,
    header: rust_htslib::bam::Header,
}

#[derive(Debug, Copy, Clone)]
enum Bucket {
    None,
    PerPosition,
    PerReference,
    PerRegion,
}

pub struct Engine {
    filters: Vec<crate::filters::Filter>,
    matcher: ReadToGeneMatcher,
    umi_config: Option<crate::config::UmiConfig>,
    cell_barcode: Option<crate::barcodes::CellBarcodes>,
    output: Arc<Mutex<Output>>,
}

fn overlapping_features(
    trees: &HashMap<String, (OurTree, Vec<String>)>,
    id_to_aggr_id: &HashMap<String, String>,
) -> Vec<(String, String, String)> {
    let mut res = Vec::new();
    for (chr, (tree, ids)) in trees.iter() {
        for entry in tree.find(0..u32::MAX) {
            let mut gene_name_a = None;
            for entry2 in tree.find(entry.interval().clone()) {
                if gene_name_a.is_none() {
                    let exon_number = entry.data().0;
                    let exon_id = &ids[exon_number as usize];
                    gene_name_a = Some(
                        id_to_aggr_id
                            .get(exon_id)
                            .with_context(|| format!("Could not find id to aggr_id? {exon_id}"))
                            .unwrap(),
                    );
                }
                let gene_name_b = {
                    let exon_number = entry2.data().0;
                    let exon_id = &ids[exon_number as usize];
                    id_to_aggr_id
                        .get(exon_id)
                        .expect("Could not find id to aggr_id?")
                };
                if *gene_name_a.as_ref().unwrap() == gene_name_b {
                    continue;
                }
                {
                    //we have more than one feature in this region, so we have overlapping features
                    let desc_a = format!(
                        "{}:{}..{}",
                        gene_name_a.unwrap(),
                        entry.interval().start,
                        entry.interval().end,
                    );
                    let desc_b = format!(
                        "{}:{}..{}",
                        gene_name_b,
                        entry2.interval().start,
                        entry2.interval().end,
                    );
                    res.push((chr.clone(), desc_a, desc_b));
                }
            }
        }
    }
    res
}

fn any_split_features(entries: &GTFEntrys, entry_id_attribute: &str) -> Result<bool> {
    let mut seen = HashSet::new();
    for key in entries
        .vec_attributes
        .get(entry_id_attribute)
        .context("entry without id attribute")?
    {
        if !seen.insert(key) {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Engine {
    #[allow(clippy::too_many_arguments)]
    pub fn from_gtf(
        mut gtf_entries: HashMap<String, GTFEntrys>,
        entry_kind: &str,
        aggregation_id_attribute: &str,
        filters: Vec<crate::filters::Filter>,
        umi_config: Option<crate::config::UmiConfig>,
        cell_barcode: Option<crate::barcodes::CellBarcodes>,
        count_strategy: crate::config::Strategy,
        output: Output,
    ) -> Result<Self> {
        let feature_entries =  gtf_entries
                .remove(entry_kind)
                .with_context(||format!("No GTF entries found for feature {}. Necessary to know where to split the genome productivly.", entry_kind))?;

        //we need to map them to the aggregation_id_attribute...
        //what do we need the entry_id_attribute anyway?
        //I think it's necessary in region dedup / feature counts reproduction.
        //but here we should map to the aggregation_id_attribute, because that's what we sup up on.
        let feature_trees = build_trees_from_gtf(aggregation_id_attribute, &feature_entries)
            .context("Failed to build feature trees from GTF")?;

        // where can we separate the chunks?
        let split_trees = if any_split_features(&feature_entries, aggregation_id_attribute)? {
            build_trees_from_gtf_merged(aggregation_id_attribute, &feature_entries)
                .context("Failed to build split trees from GTF")?
        } else {
            feature_trees.clone()
        };
        if let Some(umi_config) = umi_config.as_ref() {
            if matches!(umi_config.bucket, DeduplicationBucket::PerRegion) {
                if !matches!(
                    count_strategy.multi_region,
                    crate::config::MultiRegionHandling::Drop
                ) {
                    //what are we doing with multi hitting reads anyway
                    //I think we're panic when they happen.
                    //
                    //at least it's too conservative when it's not considering the strand,
                    //and the user's counting strand aware...
                    let id_to_aggr_id = HashMap::from_iter(
                        feature_entries
                            .vec_attributes
                            .get(aggregation_id_attribute)
                            .context("entry without id attribute")?
                            .iter()
                            .zip(
                                feature_entries
                                    .vec_attributes
                                    .get(aggregation_id_attribute)
                                    .context("entry without aggregation id attribute")?
                                    .iter(),
                            )
                            .map(|(a, b)| (a.clone(), b.clone())),
                    );
                    let overlap = overlapping_features(&feature_trees, &id_to_aggr_id);
                    if !overlap.is_empty() {
                        eprintln!(
                            "Overlapping features (considering aggregation attribute {})",
                            aggregation_id_attribute
                        );
                        for (chr, id1, id2) in overlap {
                            eprintln!("{}: {} and {}", chr, id1, id2);
                        }
                        bail!(
                            "In PerRegion quantification, if multi_region is not 'drop', regions may not overlap. Fix your input GTF/GFF."
                        );
                    }
                }
            }
        }

        /* let feature_trees = if entry_id_attribute == aggregation_id_attribute {
            split_trees.clone()
        } else {
            build_trees_from_gtf(
                entry_id_attribute,
                &gtf_entries.remove(entry_kind).expect("unreachable"),
            )
            .context("Failed to build feature trees")?
        }; */

        Ok(Engine {
            matcher: ReadToGeneMatcher::TreeMatcher(TreeMatcher {
                reference_to_count_trees: feature_trees,
                reference_to_aggregation_trees: split_trees,
                count_strategy,
            }),
            filters,
            umi_config,
            cell_barcode,
            output: Arc::new(Mutex::new(output)),
        })
    }
    pub fn from_references(
        references: Vec<(String, i32, u64)>,
        filters: Vec<crate::filters::Filter>,
        umi_config: Option<crate::config::UmiConfig>,
        cell_barcode: Option<crate::barcodes::CellBarcodes>,
        count_strategy: crate::config::Strategy,
        output: Output,
    ) -> Result<Self> {
        let tids_to_include: Vec<i32> = references
            .iter()
            .map(|(_name, tid, _length)| *tid)
            .collect();
        Ok(Engine {
            matcher: ReadToGeneMatcher::ReferenceMatcher(ReferenceMatcher {
                tids_to_include,
                direction: count_strategy.direction,
            }),
            filters,
            umi_config,
            cell_barcode,
            output: Arc::new(Mutex::new(output)),
        })
    }

    pub fn from_bam_tag(
        tag: [u8; 2],
        filters: Vec<crate::filters::Filter>,
        umi_config: Option<crate::config::UmiConfig>,
        cell_barcode: Option<crate::barcodes::CellBarcodes>,
        output: Output,
    ) -> Self {
        assert!(
            tag[0] == tag[0].to_ascii_uppercase(),
            "BAM tag must be uppercase"
        );
        assert!(
            tag[1] == tag[1].to_ascii_uppercase(),
            "BAM tag must be uppercase"
        );
        Engine {
            matcher: ReadToGeneMatcher::TagMatcher(TagMatcher { tag }),
            filters,
            umi_config,
            cell_barcode,
            output: Arc::new(Mutex::new(output)),
        }
    }

    pub fn quantify_bam(
        mut self,
        bam_path: impl AsRef<Path>,
        index_path: Option<&Path>,
        output_path: impl AsRef<Path>,
        write_output_bam: bool,
        max_skip_len: u32,
        correct_reads_for_clipping: bool,
    ) -> Result<()> {
        //check whether the bam file can be openend
        //and we need it for the chunking
        let bam_filename = bam_path.as_ref();
        let index_filename: Option<&Path> = index_path;
        let bam = crate::io::open_indexed_bam(bam_filename, index_filename.as_ref())?;

        let bam_header = bam.header();
        for filter in self.filters.iter_mut() {
            filter.init(bam_header).context("filter init failed")?;
        }

        // prepare output bam (if requested)
        let output_prefix: &Path = output_path.as_ref();
        let output_bam_info = match write_output_bam {
            true => {
                //create the output directory if it does not exist
                let od = output_prefix.join("annotated.bam.temp");
                if od.exists() {
                    //remove the whole tree
                    ex::fs::remove_dir_all(&od).with_context(|| {
                        format!("Failed to remove existing directory: {}", od.display())
                    })?;
                }
                std::fs::create_dir_all(&od).with_context(|| {
                    format!("Failed to create bam output directory: {}", od.display())
                })?;
                let header = rust_htslib::bam::Header::from_template(bam.header());

                Some(OutputBamInfo {
                    output_bam_path: od,
                    header,
                })
            }

            false => None,
        };
        let chunks = {
            let mut chunks = self.matcher.generate_chunks(bam)?;
            if chunks.is_empty() {
                bail!(
                    "No chunks generated. This might be because the BAM file is empty (at least on the references requested) or the matcher did not find any regions to quantify."
                );
            }
            //filter chunks if reference filter is in use.
            for f in self.filters.iter() {
                if let crate::filters::Filter::Reference(reference_filter) = f {
                    match reference_filter.action {
                        crate::filters::KeepOrRemove::KeepOnly => {
                            chunks.retain(|c| reference_filter.references.contains(&c.chr));
                        }
                        crate::filters::KeepOrRemove::Remove => {
                            chunks.retain(|c| !reference_filter.references.contains(&c.chr));
                        }
                    }
                }
            }
            chunks
        };

        //perform the counting
        let chunk_names = chunks.iter().map(|c| c.str_id()).collect::<Vec<_>>();

        let pool = rayon::ThreadPoolBuilder::new().build().unwrap();

        let max_skip_len = if correct_reads_for_clipping {
            assert!(max_skip_len < i32::MAX as u32);
            max_skip_len
        } else {
            0u32
        };
        let capture_coverage = self.output.lock().unwrap().capture_coverage();

        let aggregated = pool.install(|| {
            let result: Result<()> = chunks
                .into_par_iter()
                .try_for_each(|chunk| -> Result<()> {
                    {
                        let mut bam =
                            crate::io::open_indexed_bam(bam_filename, index_filename).unwrap();
                        // Within one chunk, the reads we see will fit the same genes,
                        // over and over,
                        // so interning the strings is a good memory saving measure.
                        let mut interner = StringInterner::default();
                        let mut read_catcher: BTreeMap<i32, PerPosition> = BTreeMap::new();
                        let mut output_catcher = self
                            .output
                            .lock()
                            .expect("Another thread panicked, output no longer available.")
                            .per_chunk();

                        let mut idx_to_annotation_decision =
                            output_bam_info.as_ref().map(|_| HashMap::new());

                        let mut current_pos = 0i32;

                        bam.fetch((
                            chunk.tid,
                            chunk.start as u64,
                            (chunk.stop + max_skip_len) as u64, // this is a correctness issue
                                                                // We'll read unnecessary reads here,
                                                                // just to discard them because their corrected position is beyond the region
                                                                // but there might be a read there that is corrected to
                                                                // be within.
                        ))?;
                        let mut read = bam::Record::new();
                        let mut orig_index = 0;
                        let mut debug_processed_positions: HashSet<i32> = HashSet::new();

                        let bucket_mode = match self.umi_config.as_ref().map(|x| &x.bucket) {
                            Some(crate::deduplication::DeduplicationBucket::PerPosition) => {
                                Bucket::PerPosition
                            }
                            Some(crate::deduplication::DeduplicationBucket::PerReference) => {
                                Bucket::PerReference
                            }
                            Some(crate::deduplication::DeduplicationBucket::PerRegion) => {
                                Bucket::PerRegion
                            }
                            None => Bucket::None,
                        };

                        while let Some(next_pos) = self.read_until_next_pos(
                            &mut bam,
                            &mut read,
                            &mut orig_index,
                            &chunk,
                            max_skip_len,
                            &mut interner,
                            current_pos,
                            &mut read_catcher,
                            bucket_mode,
                            capture_coverage,
                        )? {
                            let remaining_positions =
                                read_catcher.split_off(&(current_pos - max_skip_len as i32));
                            let done_positions = read_catcher;
                            read_catcher = remaining_positions;
                            for (done_pos, block) in done_positions.into_iter() {
                                if debug_processed_positions.contains(&done_pos) {
                                    panic!("We are processing the same position twice. Bug");
                                }
                                match bucket_mode {
                                    Bucket::PerRegion | Bucket::PerReference => {
                                        panic!("In-between bucket processing should not happen in these modes. Bug");
                                    },
                                    _ => {}
                                }
                                //
                                debug_processed_positions.insert(done_pos);
                                self.capture_read_block(
                                    block,
                                    &mut output_catcher,
                                    idx_to_annotation_decision.as_mut(),
                                    &mut interner,
                                    &chunk,
                                )?;
                            }
                            current_pos = next_pos;
                        }
                        info!("Done all blocks");
                        //capture eventual remaining blocks
                        for (done_pos, block) in read_catcher.into_iter() {
                            if debug_processed_positions.contains(&done_pos) {
                                panic!("We are processing the same position twice.Bug");
                            }
                            /* 
                            * This paranoia check ended when we started storing
                            * the clipping corrected position, not the Dedup-group
                            * position in here.
                            * for read in &block.reads_forward {
                                if let AnnotatedRead::Counted(info) = &read.0 {
                                    assert_eq!(info.corrected_position, done_pos);
                                }
                            }

                            for read in &block.reads_reverse {
                                if let AnnotatedRead::Counted(info) = &read.0 {
                                    assert_eq!(info.corrected_position, done_pos);
                                }
                            } */

                            self.capture_read_block(
                                block,
                                &mut output_catcher,
                                idx_to_annotation_decision.as_mut(),
                                &mut interner,
                                &chunk,
                            )?;
                        }

                        self.output
                            .lock()
                            .expect("Another thread panicked, output no longer available.")
                            .count_reads(&chunk, &interner, output_catcher)
                            .context("Failed to count reads")?;

                        if let Some(OutputBamInfo {
                            output_bam_path,
                            header,
                        }) = output_bam_info.as_ref()
                        {
                            Self::write_annotated_reads(
                                &mut bam,
                                &chunk,
                                idx_to_annotation_decision.take().unwrap(),
                                output_bam_path,
                                header,
                                max_skip_len,
                                &interner,
                                self.umi_config.as_ref(),
                            )
                            .context("Failed to write output bam")?;
                        }
                    }
                    Ok(())
                });
            result
        });

        if let Err(err) = aggregated {
            bail!("Errors occurred during quantification: {:?}", err);
        }

        let output = Arc::into_inner(self.output).context("Failed to retrieve output from arc")?;
        let output = output
            .into_inner()
            .context("Failed to unlock output mutex")?;
        output.finish(&chunk_names, self.cell_barcode.as_ref())?;

        if let Some(OutputBamInfo {
            output_bam_path,
            header,
        }) = output_bam_info
        {
            combine_temporary_bams(&chunk_names, output_bam_path, output_prefix, header)?;
            /* println!(
                "Output written to: {}",
                output_prefix.join("annotated.bam").display()
            ); */
        }

        Ok(())
    }

    ///All reads that are going to be in this position block have been captured.
    fn capture_read_block(
        &self,
        mut read_block: PerPosition,
        output_cacher: &mut CounterPerChunk,
        mut idx_to_annotated: Option<&mut HashMap<usize, AnnotatedRead>>,
        interner: &mut OurInterner,
        chunk: &Chunk,
    ) -> Result<()> {
        let dedup_mode = self
            .umi_config
            .as_ref()
            .map(|x| x.strategy)
            .unwrap_or(crate::deduplication::DeduplicationMode::NoDedup);

        for (block, dedup_storage) in [
            (
                &mut read_block.reads_forward,
                &mut read_block.dedup_storage_forward,
            ),
            (
                &mut read_block.reads_reverse,
                &mut read_block.dedup_storage_reverse,
            ),
        ] {
            dedup_storage.finish_bucket(block, dedup_mode);
            if let Some(external_command) = self
                .umi_config
                .as_ref()
                .and_then(|x| x.external_umi_thresholder_command.as_ref())
            {
                let title = find_first_hit_gene(&block, &interner);
                crate::deduplication::apply_external_threshold(
                    external_command,
                    &title,
                    block,
                    dedup_storage,
                )?;
            }

            output_cacher
                .count_reads(&chunk, interner, &block)
                .context("Failed to count reads in read block")?;
            if let Some(idx_to_annotated) = idx_to_annotated.as_mut() {
                for (read, org_index) in block {
                    idx_to_annotated.insert(*org_index, read.clone());
                }
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn read_until_next_pos(
        &self,
        bam: &mut rust_htslib::bam::IndexedReader,
        read: &mut bam::Record,
        org_index: &mut usize,
        chunk: &Chunk,
        max_skip_len: u32,
        interner: &mut OurInterner,
        current_pos: i32,
        read_catcher: &mut BTreeMap<i32, PerPosition>,
        bucket_mode: Bucket,
        capture_coverage: bool,
    ) -> Result<Option<i32>> {
        let mut last_read_pos: Option<i32> = None;
        'outer: loop {
            if let Some(last_read_pos) = last_read_pos {
                if last_read_pos > current_pos {
                    //we are done with this chunk
                    return Ok(Some(last_read_pos));
                }
            }

            match bam.read(read) {
                Some(Ok(result)) => result,
                Some(Err(e)) => {
                    bail!(e);
                }
                None => return Ok(None),
            };

            last_read_pos = Some(
                read.pos()
                    .try_into()
                    .expect("sam read position for aligned reads should always be <=2^31-1"),
            ); //we read based on stored read position. Once that's
            //reached x+max_skip len the outer frame can process those up to x...

            let mut region_hit = None; //doing it per read, (with optional caching in the
            // matcher?) allows us fancier matchers later on
            let position_for_bounds_check = read.pos() as i32;
            let corrected_position_from_read = if max_skip_len > 0 {
                let rp = read
                    .corrected_pos(max_skip_len)
                    .expect("unaligned read found in chunk?1");
                rp
            } else {
                read.pos() as i32 //this is safe. it's an aligned read, must be <2^31
            };
            let corrected_position_for_dedup = match bucket_mode {
                Bucket::None => {
                    // no need to correct the position if we don't umi-deduplicate
                    read.pos() as i32
                }
                Bucket::PerPosition => corrected_position_from_read,
                Bucket::PerReference => {
                    // since here chunk = reference len, we simply place them to the right
                    // of all possible positions,
                    (chunk.stop + max_skip_len) as i32 // a position beyond the end of the
                    // chunk. Which means we collect all reads on this reference.
                }
                Bucket::PerRegion => {
                    // we have a handy low-digit id for each region in a chunk thanks
                    // to our string interning of the region names
                    // we use that to place the reads in a virtual position after the chunk.
                    // one value per region...
                    if region_hit.is_none() {
                        region_hit = Some(self.matcher.hits(chunk, read, interner)?)
                    }
                    let start = (chunk.stop + max_skip_len) as i32;
                    let rh = region_hit.as_ref().unwrap();
                    match rh.0.len() {
                        //.0 is the 'correct orientation matches'
                        0 => start,
                        1 => {
                            let region_no = rh.0[0].to_usize() + 1;
                            let region_no: i32 = region_no
                                .try_into()
                                .expect("(local) Region number should fit into i32");
                            start
                                .checked_add(region_no)
                                .expect("Genes in region, plus chunk size exceeding i32")
                        }
                        /*
                        _ => {
                            //I need to map each combination of regions to a unique number
                            let region_no: usize = 1
                                + interner.len()
                                + cantor_pair(rh.0[0].to_usize(), rh.0[1].to_usize());
                            let region_no: i32 = region_no
                                .try_into()
                                .expect("(local) Region number (combination )should fit into i32");
                            start
                                .checked_add(region_no)
                                .expect("Genes in region, plus chunk size exceeding i32")
                        }*/
                        _ => {
                            panic!(
                                "When quantifying per-region, regions must not overlap. Also this should have been caught earlier during region setup (for multi_region = 'count_both), or the read should not have had regions (for multi_region='drop')."
                            );
                            // we're checking this before hand see any_overlapping_features
                            // the other option would be to silently not count them (bad)
                            // or somehow multiply them for both buckets (too much implementation)
                            // so we got with explicitly not counting them
                        }
                    }
                }
            };

            let output = read_catcher
                .entry(corrected_position_for_dedup)
                .or_insert_with(|| PerPosition {
                    reads_forward: Vec::new(),
                    reads_reverse: Vec::new(),
                    dedup_storage_forward: DedupPerBucket::new(
                        self.umi_config.is_some(),
                        self.cell_barcode.is_some(),
                    ),
                    dedup_storage_reverse: DedupPerBucket::new(
                        self.umi_config.is_some(),
                        self.cell_barcode.is_some(),
                    ),
                });
            let (res, dedup_storage) = if read.is_reverse() {
                (&mut output.reads_reverse, &mut output.dedup_storage_reverse)
            } else {
                (&mut output.reads_forward, &mut output.dedup_storage_forward)
            };
            if (chunk.start > 0 && position_for_bounds_check < chunk.start as i32)
                    //reads in the first chunk, that would've started to the left are
                    //also accepted
                 || (position_for_bounds_check >= chunk.stop as i32)
            {
                //this ensures we count a read only in the chunk where it's left most
                //pos is in.
                /* dbg!(
                    "not in region",
                    std::str::from_utf8(read.qname()).unwrap(),
                    corrected_position,
                    chunk
                ); */
                res.push((AnnotatedRead::NotInRegion, *org_index));
                *org_index += 1;
                continue;
            }

            for f in self.filters.iter() {
                if f.remove_read(read) {
                    // if the read does not pass the filter, skip it
                    res.push((AnnotatedRead::Filtered, *org_index));
                    *org_index += 1;
                    continue 'outer;
                }
            }

            let barcode: Option<BString> = {
                match self.cell_barcode.as_ref() {
                    Some(cb) => {
                        let bc = cb.extract(read).context("barcode extraction failed")?; // an error
                        match bc {
                            Some(uncorrected) => {
                                // if we have a barcode, correct it
                                let corrected_barcode = cb.correct(&uncorrected);
                                match corrected_barcode {
                                    Some(bc) => Some(bc.into()),
                                    None => {
                                        res.push((
                                            AnnotatedRead::BarcodeNotInWhitelist(
                                                uncorrected.clone(),
                                            ),
                                            *org_index,
                                        ));
                                        *org_index += 1;
                                        continue;
                                    }
                                }
                            }
                            None => {
                                res.push((AnnotatedRead::NoBarcode, *org_index));
                                *org_index += 1;
                                continue;
                            }
                        }
                    }
                    None => None,
                }
            };
            let umi: Option<BString> = {
                match self.umi_config.as_ref() {
                    Some(x) => match x.extractor.extract(read)? {
                        Some(umi) => Some(umi.into()),
                        None => {
                            res.push((AnnotatedRead::NoUMI, *org_index));
                            *org_index += 1;
                            continue;
                        }
                    },
                    None => None,
                }
            };
            if region_hit.is_none() {
                region_hit = Some(self.matcher.hits(chunk, read, interner)?)
            }
            let (genes_hit_correct, genes_hit_reverse) = region_hit.as_ref().unwrap();

            for f in self.filters.iter() {
                if f.remove_read_after_annotation(
                    read,
                    barcode.as_ref(),
                    umi.as_ref(),
                    &genes_hit_correct,
                    &genes_hit_reverse,
                    interner,
                ) {
                    // if the read does not pass the filter, skip it
                    res.push((AnnotatedRead::Filtered, *org_index));
                    *org_index += 1;
                    continue 'outer;
                }
            }

            let do_accept: AcceptReadResult =
                dedup_storage.accept_read(read, res.len(), umi.as_ref(), barcode.as_ref());
            match do_accept {
                AcceptReadResult::Duplicated => {
                    res.push((
                        AnnotatedRead::new_exact_duplicate(corrected_position_from_read),
                        *org_index,
                    ));
                    *org_index += 1;
                }
                AcceptReadResult::New => {
                    let covered_bases = if capture_coverage {
                        Some(
                            read.aligned_pairs()
                                .map(|item| -> i32 {
                                    item[1] // that's the reference position
                                        .try_into()
                                        .expect("Aligned position did not fit in i32")
                                })
                                .collect(),
                        )
                    } else {
                        None
                    };
                    let info = AnnotatedReadInfo {
                        corrected_position: corrected_position_from_read,
                        reverse: read.is_reverse(),
                        hits: Hits {
                            correct: genes_hit_correct.clone(),
                            reverse: genes_hit_reverse.clone(),
                        },
                        umi,
                        barcode,
                        mapping_priority: (
                            read.no_of_alignments().try_into().unwrap_or(255),
                            read.mapq(),
                        ),
                        covered_bases,
                    };
                    res.push((AnnotatedRead::Counted(Box::new(info)), *org_index));
                    *org_index += 1;
                }
                AcceptReadResult::DuplicateButPrefered(idx_to_set_duplicate) => {
                    let (_old, old_org_index) = &res[idx_to_set_duplicate];
                    res[idx_to_set_duplicate] = (
                        AnnotatedRead::new_exact_duplicate(corrected_position_from_read),
                        *old_org_index,
                    );
                    let covered_bases = if capture_coverage {
                        Some(
                            read.aligned_pairs()
                                .map(|item| -> i32 {
                                    item[1] // that's the reference position
                                        .try_into()
                                        .expect("Aligned position did not fit in i32")
                                })
                                .collect(),
                        )
                    } else {
                        None
                    };

                    let info = AnnotatedReadInfo {
                        corrected_position: corrected_position_from_read,
                        reverse: read.is_reverse(),
                        hits: Hits {
                            correct: genes_hit_correct.clone(),
                            reverse: genes_hit_reverse.clone(),
                        },
                        umi,
                        barcode,
                        mapping_priority: (
                            read.no_of_alignments().try_into().unwrap_or(255),
                            read.mapq(),
                        ),
                        covered_bases,
                    };
                    res.push((AnnotatedRead::Counted(Box::new(info)), *org_index));
                    *org_index += 1;
                }
            }
        }
    }

    fn write_annotated_reads(
        bam: &mut rust_htslib::bam::IndexedReader,
        chunk: &Chunk,
        mut idx_to_annotated: HashMap<usize, AnnotatedRead>,
        out_bam_path: &Path,
        header: &rust_htslib::bam::Header,
        max_skip_len: u32,
        interner: &OurInterner,
        umi_config: Option<&crate::config::UmiConfig>,
    ) -> Result<()> {
        let mut out_bam = rust_htslib::bam::Writer::from_path(
            out_bam_path.join(format!("{}.bam", chunk.str_id())),
            header,
            rust_htslib::bam::Format::Bam,
        )?;
        /* let idx_to_annotated: HashMap<usize, &AnnotatedRead> = annotated_reads
        .iter()
        .map(|(read, org_index)| (*org_index, read))
        .collect(); */
        bam.fetch((
            chunk.tid,
            chunk.start as u64,
            (chunk.stop + max_skip_len) as u64, // this is a correctness issue
                                                // We'll read unnecessary reads here,
                                                // just to discard them because their correceted position is beyond the region
                                                // but there might be a read there that is.
        ))?;
        let mut read = bam::Record::new();
        let mut ii = 0;
        let write_xp = umi_config
            .map(|umi_config| {
                matches!(
                    umi_config.bucket,
                    crate::deduplication::DeduplicationBucket::PerPosition
                )
            })
            .unwrap_or(false);
        while let Some(bam_result) = bam.read(&mut read) {
            bam_result?;
            // must advance on every read, the match below 'continue's
            let idx = ii;
            ii += 1;
            if let Some(anno_read) = idx_to_annotated.get_mut(&idx) {
                //remove old tags
                for tag in [b"XF", b"XQ", b"XR", b"XP", b"CB", b"RX"] {
                    read.remove_aux(tag).ok();
                }
                match anno_read {
                    AnnotatedRead::NotInRegion => continue,
                    AnnotatedRead::Filtered => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(1))?;
                    }
                    /* AnnotatedRead::FilteredInQuant => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(2))?;
                    } */
                    AnnotatedRead::ExactUmiDuplicate(info) => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(3))?;
                        if write_xp {
                            read.replace_aux(
                                b"XP",
                                //convert back into sam's 1 based coordinates.
                                rust_htslib::bam::record::Aux::I32(info.corrected_position + 1i32),
                            )?;
                        }
                    }
                    AnnotatedRead::ApproximateUmiDuplicate(info) => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(7))?;
                        if write_xp {
                            read.replace_aux(
                                b"XP",
                                //convert back into sam's 1 based coordinates.
                                rust_htslib::bam::record::Aux::I32(info.corrected_position + 1i32),
                            )?;
                        }
                    }
                    AnnotatedRead::BarcodeNotInWhitelist(uncorrected_barcode) => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(4))?;
                        read.replace_aux(
                            b"CR",
                            rust_htslib::bam::record::Aux::String(
                                std::str::from_utf8(uncorrected_barcode).unwrap_or("non-utf8"),
                            ),
                        )?;
                    }
                    AnnotatedRead::NoBarcode => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(5))?;
                    }

                    AnnotatedRead::NoUMI => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(6))?;
                    }

                    AnnotatedRead::RemovedByExternalUmiTreshold => {
                        read.replace_aux(b"XF", rust_htslib::bam::record::Aux::U8(8))?;
                    }
                    AnnotatedRead::Counted(info) => {
                        //we have a read that was annotated
                        //write it to the output bam
                        let mut tag = String::new();
                        let mut first = true;

                        for gene in info.hits.correct.iter().sorted() {
                            if !first {
                                tag.push(',')
                            }
                            first = false;
                            tag.push_str(
                                interner.resolve(*gene).expect("string de-interning failed"),
                            );
                        }
                        read.replace_aux(b"XQ", rust_htslib::bam::record::Aux::String(&tag))?;

                        let mut tag = String::new();
                        let mut first = true;
                        for gene in info.hits.reverse.iter().sorted() {
                            if !first {
                                tag.push(',')
                            }
                            first = false;
                            tag.push_str(
                                interner.resolve(*gene).expect("string de-interning failed"),
                            );
                        }
                        read.replace_aux(b"XR", rust_htslib::bam::record::Aux::String(&tag))?;
                        if write_xp {
                            read.replace_aux(
                                b"XP",
                                //convert back into sam's 1 based coordinates.
                                rust_htslib::bam::record::Aux::I32(info.corrected_position + 1i32),
                            )?;
                        }

                        if let Some(cell_barcode) = info.barcode.as_ref() {
                            read.replace_aux(
                                b"CB",
                                rust_htslib::bam::record::Aux::String(
                                    std::str::from_utf8(cell_barcode).expect("barcode wasn't utf8"),
                                ),
                            )?;
                        }
                        if let Some(umi) = info.umi.as_ref() {
                            read.replace_aux(
                                b"RX",
                                rust_htslib::bam::record::Aux::String(
                                    std::str::from_utf8(umi).expect("barcode wasn't utf8"),
                                ),
                            )?;
                        }
                    }
                }
                out_bam.write(&read)?;
            }
        }
        Ok(())
    }
}

fn combine_temporary_bams(
    chunk_names: &[String],
    temp_dir: PathBuf,
    output_prefix: &Path,
    output_header: rust_htslib::bam::Header,
) -> Result<()> {
    //write the bam file from the generated chunks.
    // We need to do them in the right order. That means
    // we need to split the chunk_names by their reference,
    // iterate them in the order of the reference in the header
    // (and by position)
    let sorted_chunk_names = {
        let mut res = Vec::new();
        let hv: rust_htslib::bam::HeaderView =
            rust_htslib::bam::HeaderView::from_header(&output_header);
        for target in hv.target_names() {
            let target_name = String::from_utf8(target.to_vec())
                .expect("Failed to convert target name to string");
            let target_chunks = chunk_names.iter().filter(|&x| {
                x.split_once(":").expect("chunk name format unexpected").0 == target_name
            });
            //now verify that they're sorted by position
            let mut last_pos = 0;
            for chunk_name in target_chunks {
                let parts: Vec<&str> = chunk_name.split(':').collect();
                if parts.len() != 3 {
                    bail!(
                        "Chunk name {} is not in the expected format <chr>:<start>:<stop>",
                        chunk_name
                    );
                }
                let pos: u32 = parts[1]
                    .parse()
                    .context("Failed to parse position from chunk name")?;
                if pos < last_pos {
                    bail!(
                        "Chunk names are not sorted by position: {} < {}",
                        pos,
                        last_pos
                    );
                }
                last_pos = pos;
                res.push(format!("{}.bam", chunk_name));
            }
        }
        res
    };
    {
        let mut writer = rust_htslib::bam::Writer::from_path(
            output_prefix.join("annotated.bam"),
            &output_header,
            rust_htslib::bam::Format::Bam,
        )
        .expect("Failed to create BAM writer");
        for chunk_name in sorted_chunk_names {
            let mut input_bam =
                rust_htslib::bam::Reader::from_path(temp_dir.join(chunk_name.as_str()))
                    .context("Failed to open a chunk of the output BAM to aggregate")?;
            let mut read = bam::Record::new();
            while let Some(bam_result) = input_bam.read(&mut read) {
                bam_result.context("Failed to read BAM record")?;
                writer.write(&read).context("Failed to write BAM record")?;
            }
        }
    }
    rust_htslib::bam::index::build(
        output_prefix.join("annotated.bam"),
        None,
        rust_htslib::bam::index::Type::Bai,
        0,
    )
    .context("Failed to build BAM index")?;
    //remove the temporary directory
    ex::fs::remove_dir_all(&temp_dir).with_context(|| {
        format!(
            "Failed to remove temporary BAM directory: {}",
            temp_dir.display()
        )
    })?;
    Ok(())
}

pub struct TreeMatcher {
    reference_to_count_trees: HashMap<String, (OurTree, Vec<String>)>,
    reference_to_aggregation_trees: HashMap<String, (OurTree, Vec<String>)>,
    count_strategy: crate::config::Strategy,
}

impl TreeMatcher {
    fn generate_chunks(&self, bam: rust_htslib::bam::IndexedReader) -> Result<Vec<Chunk>> {
        let cg = ChunkedGenome::new(&self.reference_to_aggregation_trees, bam)?; // can't get the ParallelBridge to work with our lifetimes.
        Ok(cg.iter().collect())
    }

    fn hits(
        &self,
        chunk: &Chunk,
        read: &rust_htslib::bam::record::Record,
        interner: &mut OurInterner,
    ) -> Result<(
        Vec<string_interner::symbol::SymbolU32>,
        Vec<string_interner::symbol::SymbolU32>,
    )> {
        use crate::config::MatchDirection;
        let (tree, gene_ids) = self
            .reference_to_count_trees
            .get(&chunk.chr)
            .expect("Chr not found in trees");
        let blocks = read.blocks();

        if let crate::config::OverlapMode::Union = self.count_strategy.overlap {
            let mut gene_nos_seen_match = Vec::new();
            let mut gene_nos_seen_reverse = Vec::new();
            //todo: I don't like having this duplication
            for iv in blocks.iter() {
                /* if chunk.interval_outside(iv.0, iv.1) {
                    // We count reads only in the chunk where their left most position is.
                    // but that means we need to be careful to count all their blocks,
                    // even if they ain't in the current chunk.
                } */
                //todo: consider using either a bitset for the overlap range,
                //or no overlap range at all when doing Union.
                for r in tree.find(iv.0..iv.1) {
                    let entry = r.data();
                    let gene_no = entry.0;
                    let region_strand = entry.1;
                    let target = match (
                        &self.count_strategy.direction,
                        read.is_reverse(),
                        region_strand,
                    ) {
                        (MatchDirection::Forward, false, Strand::Forward) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Forward, false, Strand::Reverse) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Forward, true, Strand::Forward) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Forward, true, Strand::Reverse) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Forward, _, Strand::Unstranded) => {
                            &mut gene_nos_seen_match
                        }

                        (MatchDirection::Reverse, false, Strand::Forward) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Reverse, false, Strand::Reverse) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Reverse, true, Strand::Forward) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Reverse, true, Strand::Reverse) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Reverse, _, Strand::Unstranded) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Ignore, _, _) => &mut gene_nos_seen_match,
                    };
                    let gene_id = interner.get_or_intern(&gene_ids[gene_no as usize]);
                    if !target.iter().any(|x| *x == gene_id) {
                        // if we haven't seen this gene yet, add it
                        target.push(gene_id);
                    }
                }
            }
            for gg in [&mut gene_nos_seen_match, &mut gene_nos_seen_reverse] {
                match self.count_strategy.multi_region {
                    crate::config::MultiRegionHandling::Drop => {
                        if gg.len() > 1 {
                            // if there are multiple genes, drop them
                            gg.clear();
                        }
                    }
                    crate::config::MultiRegionHandling::CountBoth => {
                        //do nothing.
                    }
                }
            }
            Ok((gene_nos_seen_match, gene_nos_seen_reverse))
        } else {
            let mut gene_nos_seen_match =
                HashMap::<string_interner::symbol::SymbolU32, Vec<std::ops::Range<u32>>>::new();
            let mut gene_nos_seen_reverse =
                HashMap::<string_interner::symbol::SymbolU32, Vec<std::ops::Range<u32>>>::new();
            let mut bases_aligned = 0u32;
            for iv in blocks.iter() {
                bases_aligned += iv.1 - iv.0;
                /* if chunk.interval_outside(iv.0, iv.1) { same argument as above...
                    // if this block is outside of the region
                    // don't count it at all.
                    // if it is on a block boundary
                    // only count it for the left side.
                    // which is ok, since we place the blocks to the right
                    // of our intervals.
                    continue;
                } */
                //todo: consider using either a bitset for the overlap range,
                //or no overlap range at all when doing Union.
                for r in tree.find(iv.0..iv.1) {
                    let entry = r.data();
                    let found_interval = r.interval();
                    let intersected_interval =
                        found_interval.start.max(iv.0)..found_interval.end.min(iv.1);

                    let gene_no = entry.0;
                    let region_strand = entry.1;
                    let target = match (
                        &self.count_strategy.direction,
                        read.is_reverse(),
                        region_strand,
                    ) {
                        (MatchDirection::Forward, false, Strand::Forward) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Forward, false, Strand::Reverse) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Forward, true, Strand::Forward) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Forward, true, Strand::Reverse) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Forward, _, Strand::Unstranded) => {
                            &mut gene_nos_seen_match
                        }

                        (MatchDirection::Reverse, false, Strand::Forward) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Reverse, false, Strand::Reverse) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Reverse, true, Strand::Forward) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Reverse, true, Strand::Reverse) => {
                            &mut gene_nos_seen_reverse
                        }
                        (MatchDirection::Reverse, _, Strand::Unstranded) => {
                            &mut gene_nos_seen_match
                        }
                        (MatchDirection::Ignore, _, _) => &mut gene_nos_seen_match,
                    };

                    let gene_id = interner.get_or_intern(&gene_ids[gene_no as usize]);
                    match target.entry(gene_id) {
                        std::collections::hash_map::Entry::Occupied(mut e) => {
                            e.get_mut().push(intersected_interval);
                        }
                        std::collections::hash_map::Entry::Vacant(e) => {
                            e.insert(vec![intersected_interval]);
                        }
                    }
                }
            }
            let gene_nos_seen_match = apply_count_strategy(
                &self.count_strategy,
                gene_nos_seen_match,
                bases_aligned as usize,
            );
            let gene_nos_seen_reverse = apply_count_strategy(
                &self.count_strategy,
                gene_nos_seen_reverse,
                bases_aligned as usize,
            );

            Ok((gene_nos_seen_match, gene_nos_seen_reverse))
        }
    }
}

pub struct TagMatcher {
    tag: [u8; 2],
}

impl TagMatcher {
    fn generate_chunks(&self, mut bam: rust_htslib::bam::IndexedReader) -> Result<Vec<Chunk>> {
        let keep_tids = chunked_genome::tids_with_reads(&mut bam)?;

        Ok(bam
            .header()
            .target_names()
            .iter()
            .enumerate()
            .filter_map(|(tid, name)| {
                let name = String::from_utf8(name.to_vec())
                    .expect("Failed to convert target name to string");
                let tid: u32 = tid.try_into().expect("tid should fit into u32");
                if keep_tids.iter().any(|x| *x == tid) {
                    Some(Chunk::new(
                        name,
                        tid,
                        0,
                        u32::try_from(bam.header().target_len(tid).unwrap_or(0))
                            .expect("reference length > u32 capacitiy."),
                    ))
                } else {
                    None
                }
            })
            .collect())
    }

    fn hits(
        &self,
        _chunk: &Chunk,
        read: &rust_htslib::bam::Record,
        interner: &mut OurInterner,
    ) -> Result<(
        Vec<string_interner::symbol::SymbolU32>,
        Vec<string_interner::symbol::SymbolU32>,
    )> {
        let mut genes_hit_correct = Vec::new();
        let genes_hit_reverse = Vec::new();
        if let Ok(rust_htslib::bam::record::Aux::String(value)) = read.aux(&self.tag) {
            genes_hit_correct.push(interner.get_or_intern(value));
        }
        Ok((genes_hit_correct, genes_hit_reverse))
    }
}

pub struct ReferenceMatcher {
    tids_to_include: Vec<i32>,
    direction: MatchDirection,
}

impl ReferenceMatcher {
    fn generate_chunks(&self, bam: rust_htslib::bam::IndexedReader) -> Result<Vec<Chunk>> {
        Ok(bam
            .header()
            .target_names()
            .iter()
            .enumerate()
            .filter_map(|(tid, name)| {
                let tid: u32 = tid.try_into().expect("tid should fit into u32");
                if self.tids_to_include.iter().any(|x| *x as u32 == tid) {
                    let name = std::str::from_utf8(*name)
                        .expect("Failed to convert target name to string")
                        .to_string();
                    Some(Chunk::new(
                        name,
                        tid as u32,
                        0,
                        u32::try_from(bam.header().target_len(tid).unwrap_or(0))
                            .expect("reference length > u32 capacitiy."),
                    ))
                } else {
                    None
                }
            })
            .collect())
    }

    fn hits(
        &self,
        chunk: &Chunk,
        read: &rust_htslib::bam::Record,
        interner: &mut OurInterner,
    ) -> Result<(
        Vec<string_interner::symbol::SymbolU32>,
        Vec<string_interner::symbol::SymbolU32>,
    )> {
        let mut genes_hit_correct = Vec::new();
        let mut genes_hit_reverse = Vec::new();
        if !read.is_unmapped() {
            if match (&self.direction, read.is_reverse()) {
                (MatchDirection::Ignore, _) => true,
                (MatchDirection::Forward, true) => false,
                (MatchDirection::Forward, false) => true,
                (MatchDirection::Reverse, true) => true,
                (MatchDirection::Reverse, false) => false,
            } {
                genes_hit_correct.push(interner.get_or_intern(&chunk.chr));
            } else {
                genes_hit_reverse.push(interner.get_or_intern(&chunk.chr));
            }
        }

        Ok((genes_hit_correct, genes_hit_reverse))
    }
}

fn merged_interval_length(ivs: &mut [std::ops::Range<u32>]) -> usize {
    if ivs.is_empty() {
        return 0;
    }
    ivs.sort_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));
    let mut current_start = ivs[0].start;
    let mut current_end = ivs[0].end;
    let mut total = 0;
    for iv in ivs.iter().skip(1) {
        if iv.start <= current_end {
            // overlap, merge
            current_end = current_end.max(iv.end);
        } else {
            // no overlap, push the current interval and start a new one
            total += (current_end - current_start) as usize;
            current_start = iv.start;
            current_end = iv.end;
        }
    }
    total += (current_end - current_start) as usize;
    total
}

fn apply_count_strategy(
    count_strategy: &crate::config::Strategy,
    gene_nos: HashMap<string_interner::symbol::SymbolU32, Vec<std::ops::Range<u32>>>,
    bases_aligned: usize,
) -> Vec<string_interner::symbol::SymbolU32> {
    //now merge the intervals, and convert them into length
    let mut gg_len = gene_nos
        .into_iter()
        .map(|(k, mut v)| (k, merged_interval_length(&mut v)))
        .collect::<HashMap<SymbolU32, usize>>();
    match count_strategy.overlap {
        crate::config::OverlapMode::Union => {
            unreachable!();
            // do nothing, we keep them all
        }
        crate::config::OverlapMode::IntersectionStrict => {
            //only keep those that are fully contained in the region
            gg_len.retain(|_, v| *v == bases_aligned);
        }
        crate::config::OverlapMode::IntersectionNonEmpty => {
            let any_fully_contained = gg_len.values().any(|v| *v == bases_aligned);
            if any_fully_contained {
                // only keep those that are fully contained in the region
                gg_len.retain(|_, v| *v == bases_aligned);
            } else {
                // multiple partial overlaps, keep all.
            }
        }
    }
    match count_strategy.multi_region {
        crate::config::MultiRegionHandling::Drop => {
            if gg_len.len() > 1 {
                // if there are multiple genes, drop them
                gg_len.clear();
            }
        }
        crate::config::MultiRegionHandling::CountBoth => {
            //do nothing.
        }
    }
    gg_len.into_keys().collect()
}

///find the first gene hit from AlignedReads
fn find_first_hit_gene(reads: &Vec<(AnnotatedRead, usize)>, interner: &OurInterner) -> String {
    for (read, _) in reads.iter() {
        if let AnnotatedRead::Counted(info) = read {
            if !info.hits.correct.is_empty() {
                return interner.resolve(info.hits.correct[0]).unwrap().to_string();
            }
        }
    }
    String::new() // no hits found
}

#[cfg(test)]
mod test {
    #[test]
    fn test_merged_interval_lengths() {
        use super::merged_interval_length;
        assert_eq!(merged_interval_length(&mut []), 0);
        assert_eq!(merged_interval_length(&mut [0..10, 10..20, 20..30]), 30);
        assert_eq!(merged_interval_length(&mut [0..10, 5..15, 10..20]), 20);
        assert_eq!(merged_interval_length(&mut [0..10, 5..15, 10..25]), 25);
        assert_eq!(merged_interval_length(&mut [0..10, 20..55]), 45);
        assert_eq!(
            merged_interval_length(&mut [20..30, 45..50, 28..32]),
            10 + 5 + 2
        );
    }
}
