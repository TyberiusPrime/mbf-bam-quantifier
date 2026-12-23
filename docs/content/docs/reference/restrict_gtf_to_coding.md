---
weight: 200
title: GTF to coding transcripts
---

# mbf-restrict-gtf-to-coding

A separate binary that prepares a GTF:
it restricts protein coding genes to the transcripts that are protein coding themselves,
and leaves all other genes alone.

Typical use: count reads per gene, but not reads in the retained intron,
nonsense mediated decay or 'CDS not defined' transcripts of coding genes,
while still counting lncRNAs and other non-coding genes with all their transcripts.

It writes a plain GTF, so the result works with any counter
(featureCounts, HTSeq, STARsolo, ...), not just mbf-bam-quantifier.

```
mbf-restrict-gtf-to-coding \
    --input Homo_sapiens.GRCh38.gtf.gz \
    --output coding_restricted.gtf.gz \
    --gene-attribute gene_biotype \
    --transcript-attribute transcript_biotype \
    --value protein_coding \
    --genes-without-coding-transcripts keep
```

## Arguments

All arguments except `--genes-without-coding-transcripts` are required.

| Argument | Meaning |
|---|---|
| `--input` | GTF to read. May be compressed (gzip, zstd). |
| `--output` | GTF to write. Compressed if it ends in `.gz` (gzip) or `.zst` (zstd). Must differ from `--input`. |
| `--gene-attribute` | Attribute holding the gene's type. Ensembl: `gene_biotype`, GENCODE: `gene_type`. |
| `--transcript-attribute` | Attribute holding the transcript's type. Ensembl: `transcript_biotype`, GENCODE: `transcript_type`. |
| `--value` | Attribute value that counts as 'coding', for genes and transcripts alike. Repeat to accept several values (see below). |
| `--genes-without-coding-transcripts` | `fail` (default), `keep` or `drop`. See below. |

## What gets removed

A gene is 'coding' if its `--gene-attribute` is one of the `--value`s.
A transcript is 'coding' if its `--transcript-attribute` is one of the `--value`s.

For each coding gene, every line belonging to a non-coding transcript is removed:
the transcript line itself and its exons, CDS, UTRs, start/stop codons and so on.

Everything else is copied byte for byte:

- comment lines (`#...`)
- lines of non-coding genes, including all their transcripts
- gene lines (lines without a `transcript_id`)
- lines of coding transcripts

A summary of the counts is printed to stderr.

## Genes without coding transcripts

Some annotations contain coding genes without a single coding transcript.
In the Ensembl GRCh38 annotation (genebuild 2024-11), there are 350 such genes
with `--value protein_coding`, mostly with nonsense mediated decay,
`protein_coding_CDS_not_defined`, `protein_coding_LoF` or retained intron transcripts.

Restricting them to their coding transcripts would leave them with no exons at all,
so you need to decide what happens to them:

- `fail` - the default. Abort, list (up to 20 of) these genes, and ask you to choose.
- `keep` - leave these genes completely untouched, with all their transcripts.
- `drop` - remove every line of these genes. They disappear from the annotation,
  and therefore from downstream count tables.

## Several values: protein_coding_LoF

Recent Ensembl releases mark transcripts of genes that are protein coding
in (parts of) the population, but carry a loss of function allele in the reference genome,
as `protein_coding_LoF`. These transcripts have full CDS annotation,
and are often the gene's canonical transcript.

`--value` matches exactly, so `--value protein_coding` treats them as non-coding.
To count them as coding, give both values:

```
    --value protein_coding --value protein_coding_LoF
```

In the same annotation, this affects 50 genes:
49 have only LoF transcripts (and therefore otherwise fall under
`--genes-without-coding-transcripts`), and PKD1L2 additionally has two LoF transcripts
next to its protein coding ones.

## Errors

The converter refuses to guess. It aborts if

- a line has no `gene_id`,
- a line with a `transcript_id` has no `--transcript-attribute`,
- a gene has no `--gene-attribute` on any of its lines,
- a gene or transcript has conflicting attribute values on different lines,
- a transcript belongs to more than one gene,
- the attributes are in GFF3 style (`key=value`).

## GTF only

GFF3 is not supported: there, exon lines only carry a `Parent=` reference,
and the biotypes live on the parent transcript and gene features.
