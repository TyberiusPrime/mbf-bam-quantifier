---
weight: 110
---

# Extractors

UMIs and barcodes can be extracted from read names, sequences or tags.


To do so you define an extractor.

Available extractors are


## Regular expression within read names 

Use a regular expression to extract from name

Example

```toml

[umi]
    # ...
    extract = { mode= 'RegexName', regex= 'umi=([ACTG]{8})' } # or mode = 'regex_name'
```

Extracts the first regex group. Follows [rust regex syntax](https://docs.rs/regex/latest/regex/).


## Search in name

Search for a fixed string in read names,
then take the next `length` letters, after skipping `skip` letters.
All three keys are required (use `skip=0` to not skip anything).

Example:

```toml
[umi]
    extract = {mode= 'SearchInName', search='umi|', length=8, skip=0} # or mode = 'search_in_name'
```

(The extract sequence starts after `search`!).

Reads where `search` is not found, or the name is too short, have no UMI/barcode.


## BAM tag

Read from a BAM tag. Must be a string tag.
(`mode` may also be `tag`, `BamTag` or `bam_tag`.)

```toml
[umi]
    extract = {mode = 'Tag',  tag='XQ'}
```


## ReadRegion
Extract from a fixed region within the read

```toml
[umi]
    extract = {mode = 'ReadRegion',  start=4, stop=8} # or mode = 'read_region'
```

`start` and `stop` are 0-based positions in the read sequence as stored in the BAM, `stop` is exclusive
(so the example extracts 4 bases). `start` must be less than `stop`.
A read shorter than `stop` leads to an error.

