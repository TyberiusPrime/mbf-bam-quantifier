---
weight: 4
---

# Output section


```toml
[output]
    directory = "output" # Where do we place the output files?
    write_annotated_bam = false # if set to true, write <directory>/annotated.bam
    mode = 'Region|SingleCell|StartPositions|Coverage|None' # optional, see below.
    only_correct = false # optional. Region mode: write only the 'correct' orientation count column.
    output_effective_lengths = false # optional. GTF sources only: write <directory>/effective_lengths.tsv

```

Controls where we place the output.

## Output modes

If you leave mode off, it will default to either 
single cell quantification (if cell_barcodes are present) or region quantification (if no cell_barcodes are present). You can overwrite this if you want to, for example, deduplicate per cell, 
but count per region.

### Region

- a `counts.tsv` file with the counts per region,
  with columns being `<region_id>`, `count_correct`, `count_reverse`.
  If `only_correct = true` or `strategy.direction = 'ignore'`, there's
  just one count column, named `count`.
- a `counts.tsv.stats.tsv` with some summary statistics

The region id column header comes from your input definition. For GTF, 
it's the id_attribute,
for references it's 'reference', and for BAM_tags it's the two letter tag.

### SingleCell

(if a `[cell_barcodes]` section is present)

- [Matrix Market Exchange Format](https://math.nist.gov/MatrixMarket/formats.html)
  (that's a matrix.mtx, features.tsv, barcodes.tsv), plus `matrix.mtx.stats.tsv`.
- with `cell_barcodes.allowlist_mode = 'PerBarcode'`, the uncorrected files are kept in `raw/`
  (see the Cell Barcode section).

### StartPositions 

- a `start_positions.tsv` file with the count of each (corrected) read start position
   for both strands (columns `reference`, `start_position`, `count_correct`, `count_reverse`).
- a `start_positions.tsv.stats.tsv` with some summary statistics

Positions are in genomic coordinates, and 0 based.

Only reads that 'hit' regions are counted. 
Perhaps use bam_references as your region source if you want to count them all.

### Coverage

- a `coverage.tsv` file with the coverage of each detected position.
  Two count columns, so accounting for both strands.

Positions are in genomic coordinates, and 0 based.

Only reads that 'hit' regions are counted. 
Perhaps use bam_references as your region source if you want to count them all.


### None

Don't create count outputs.

## annotated.bam

If requested, we output the decisions on each read as `<directory>/annotated.bam`.

We add the following tags (and remove the old values of XF, XQ, XR, XP, CB and
RX if they were set in the BAM file):

Note that depending on where exactly reads are filtered or detected as duplicates,
some of the tags may not be set.

Reads on chromosomes that had no region coverage are not included in the annotated.bam

### XF - filter decision

- 1 - the read was removed by a filter
- 3 - the read was detected as an UMI duplicate
- 4 - the read's cell barcode  was not in the whitelist
- 5 - the read had no barcode
- 6 - the read had no UMI
- 7 - the read was an approximate UMI duplicate
- 8 - the read was removed by the external_umi_thresholder_command
- reads not filtered do not get an XF tag.

### XQ - correct hits

Genes (regions) hit in the correct orientation, comma separated.
Empty if the read hit no region.

### XR - reverse hits
Genes (regions) hit in the incorrect orientation, comma separated 

### XP - corrected position

The (clipping corrected, see input.correct_reads_for_clipping) position of the read,
in 1-based SAM coordinates.
Only present when deduplicating with `umi.bucket = 'PerPosition'`.

### CB corrected cell barcode
The (corrected) cell barcode of counted reads.

### CR uncorrected cell barcode
If a read's barcode was not in the allow list, the uncorrected barcode is stored here.
(otherwise this tag is not set. Note that a pre-existing CR tag is *not* removed.)

### RX - UMI
The extracted UMI of counted reads.

(There is no separate corrected UMI tag.)


