---
weight: 100
---

# UMI Section

```toml
[umi] # [UMI] works as well
    strategy.kind = 'cluster' # required. When to consider UMIs duplicates. see Below
    strategy.max_distance = 1 # required for cluster/directional/directional_starsolo, ignored otherwise
                              # (max_hamming is accepted as an alias)
    bucket = 'PerPosition' # required. What reads to consider when grouping UMIs. see below
    extract = ... # required. An Extractor. See Extractors in the navigation
    external_umi_thresholder_command = ["umi_threshold.py"] # optional. see below.
```

Enabling UMI deduplication also turns on `input.correct_reads_for_clipping`
unless you set it explicitly (see the Input section).

## Bucket

Conceptually, you only UMI deduplicate reads within one bucket.

Depending on your sequencing library preparation, you can either
make use of the read position (`PerPosition`), or count all UMIs
within one region (`PerRegion`).

Note that with PerRegion, your regions must not overlap.
(It's fine to have overlapping sub-regions within one regions in your GTF,
but the regions we ultimately quantify UMIs in must not overlap).
This is checked, unless you set `strategy.multi_region = 'drop'`.

We also have a mode `PerReference` which is an efficient 'PerGene'
for targeted sequencing aligned to custom genomes.

(Snake case aliases `per_position`, `per_region`, `per_reference` are accepted as well.)

If you're doing single cell (i.e. you have cell barcodes),
buckets are further split by (corrected) cell barcode.

## UMI Grouping

What makes a UMI a duplicate?

There is no default, you need to set `strategy.kind`.

### unique

`unique` means every distinct UMI is counted (once).

### none

No deduplication - every read is counted. (Still requires an extractor, the UMI
is extracted and e.g. available for the UMI filters).

### percentile

UMIs that have a count below 1% of the median count of the UMIs within the bucket are considered duplicates (and not counted).
Otherwise like `unique`.

(umi-tools: [`percentile`](https://umi-tools.readthedocs.io/en/latest/the_methods.html))

### cluster

All UMIs that are within `max_distance = ...` (Hamming) of each other are considered duplicates.
(The chosen read for the annotated.bam is one from the UMI with the highest count).

(umi-tools: [`cluster`](https://umi-tools.readthedocs.io/en/latest/the_methods.html), STARSolo: `1MM_all`)

### directional

Form networks with edges defined based on hamming distance threshold
(`max_distance = ...`) and `node A counts >= (2 * node B counts) - 1`.

Each connected component is considered a UMI group.

(umi-tools: [`1MM_Directional`](https://umi-tools.readthedocs.io/en/latest/the_methods.html),
STARSolo: `1MM_Directional_UMItools`)

BD Rhapsody calls this method RSEC.

### directional_starsolo

Form networks with edges defined based on hamming distance threshold
(`max_distance = ...`) and `node A counts >= (2 * node B counts) - 0`.

(Note the offset difference to 'directional').

Each connected component is considered a UMI group.

Described by STARSolo as a "same as 1MM_Directional_UMItools [see above], but
with more stringent criteria for duplicate UMIs".

I believe, this essentially just disconnects UMIs that have a count of 1 from
other UMIs in the cluster that also have a count of 1.

(StarSolo: `1MM_Directional`)

### Todo

StarSolo 1MM_all, umi-tools adjacent (same thing, maybe?)

## external_umi_thresholder_command

Requires `bucket = 'PerRegion'` or `'PerReference'`.

Some sequencing methodologies suggest running a
thresholding on UMIs per biomolecule (e.g. DBEC in BD Rhapsody(TM)).

Since these can be arbitrarily complex, we outsource these to external
scripts, which you can specify with `external_umi_thresholder_command` (as a
list of command line arguments).

The receiving command will receive a comma-separated-list of umi-counts
per biomolecule (and barcode) on stdin.

It is supposed to return a single (integer, >= 0) number on stdout:
The threshold below which we'll remove the UMIs (per barcode) from counting.

Returning anything else on stdout will result in an error
(and an aborted quantification). 
Output on stderr is ignored (but shown in case of a non-zero return code / a non-parsable result).

Reads removed this way are marked with XF=8 in the annotated BAM.

You can log the decisions by setting the environment variable `RUST_LOG=info`.
