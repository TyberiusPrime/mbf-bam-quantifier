---
weight: 101
---
# Cell Barcode Section

```toml
[cell_barcodes]
    extract = # see Extractors section

    separator_char = '_' # required. If multiple/joined barcodes, they're separated with this.
                         # (a single character, or its byte value as a number)
    max_hamming = 0 # optional, defaults to 0
    allowlist_files = ['file1.txt', 'file2.txt'] # optional. list of files with barcodes, one per line
    allowlist_mode = 'PerRead' # required. 'PerRead' or 'PerBarcode', see below
```

## 

Activate per cell (barcode) counting for single cell applications.

Optionally, filter to barcodes that are within max_hamming distance to an
entry in the allow list.

Supports combinatorial barcodes separated by `separator_char`.
In this case, you need as many allowlist files as there are distinct barcodes sections,
and we accept any combination. `max_hamming` then also applies to the total
distance over all sections.

Each allow list file must contain unique barcodes of a single length.

This changes the output into matrix.mtx format.

## allowlist_mode

### PerRead

Each read's barcode is corrected to the allow list entry within `max_hamming`
while it is being processed. Reads whose barcode can't be matched are not counted
(XF=4 in the annotated BAM, with the uncorrected barcode in `CR`).

### PerBarcode

First, everything is counted per raw (uncorrected) barcode.
Afterwards, these 'virtual cells' are folded onto the closest allow list barcode
(within `max_hamming`), breaking ties towards the barcode with more counts.

The uncorrected matrix (`matrix.mtx`, `barcodes.tsv`, `features.tsv`, `matrix.mtx.stats.tsv`)
is kept in `<output.directory>/raw/`, the corrected one is written to `<output.directory>`
(with `features.tsv` being a symlink into `raw/`).
