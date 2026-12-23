---
weight: 4
---

# Input section

The input section is mandatory.

```toml
[input]
    bam = "filename.bam"  # What BAM file to quantify
    correct_reads_for_clipping = true # optional, see below for the default.
    max_skip_length = 150 # optional, defaults to 150. See section on correct_reads_for_clipping

# one of
[input.source]
    mode = 'bam_references'
    # uses 0..length, forward for each 'reference' in the BAM file.
    # (see the References filter if you want just some of them)

[input.source]
    # assume the BAM is already annotated with the regions we're supposed to count.
    mode = 'bam_tag'
    tag = 'XX' 

[input.source]
    mode = 'gtf'
    filename = "something.gtf" # may be gz
    subformat = "GTF|GFF" # optional, auto-detected if left off
    feature = "exon" # what feature are we counting
    id_attribute = "gene_id" # the attribute we count (and sum) per. Becomes the output's region id.
    duplicate_handling = "Collapse|Rename" # optional, defaults to Collapse.
                                           # What to do with regions that occur multiple times in the GTF
                                           # e.g. exons that occur in multiple transcripts.
```

## Bam files
BAMs must be sorted and indexed in order to be quantified. 
You can use `samtools sort` and `samtools index` to do this.


## Read position correction

The argument `correct_reads_for_clipping` controls whether we adjust read positions 
for (soft) clipping, like umi-tools does. Only relevant if you deduplicate PerPosition,
or use `output.mode = 'StartPositions'`.

If left off, it defaults to `true` if UMI deduplication is enabled (that's what umi-tools does), and
to `false` otherwise. Setting it to `true` without UMI deduplication is an error,
unless `output.mode = 'StartPositions'`.

Does not influence the matching of reads to regions (genes).

`max_skip_length` controls the maximum length of a soft clip that you expect to see in your BAM.
We can only 'finish' processing a block of reads that had BAM positions of `x` once we're past `x + max_skip_length`.
You therefore want to keep this lowish to lower memory usage.

Setting this too low (and enabling `correct_reads_for_clipping`) will result in a runtime failure, 
not silently wrong results.


## Sources

### bam_references

Just use the reference in the bam file - i.e. when you have aligned to transcriptomes,
or want to quantify reads per chromosome.

### bam_references

Every reference (chromosome) in the BAM header is one region,
spanning its full length. The region id is the reference name.

### bam_tag

If you already have a bam tag that defines what region this read belongs to,
you can use the `bam_tag` source. The tag's value is the region id.

### GTF

mbf-bam-quantifier can read [GTF and GFF](https://www.ensembl.org/info/website/upload/gff.html) files.
Trigger both with `mode = 'gtf'`. The subformat is auto-detected (GFF if the attribute column contains a `=`),
but you can set it explicitly with `subformat = 'GTF'` or `subformat = 'GFF'`.

Regions sharing an `id_attribute` value are summed, so to count per gene, use
`feature = 'exon'` and `id_attribute = 'gene_id'`.

To count coding genes only on the exons of their coding transcripts,
prepare the GTF with [mbf-restrict-gtf-to-coding](../restrict_gtf_to_coding/).

#### Duplicate region handling
GTFs that contain transcripts have repeated regions, e.g. exons that occur in multiple transcripts.

By default, we 'collapse' them - identical regions (same start, stop and `id_attribute`) will be counted once.

The other option is `Rename`, which keeps the duplicates as separate regions
(renamed to `<id>-duplicate-<n>`). Reads hitting them then hit multiple regions,
and are handled according to `strategy.multi_region`.
That's what featureCounts does. (I'm not convinced this is actually a useful mode, but 
we want to be able to emulate featureCounts).






