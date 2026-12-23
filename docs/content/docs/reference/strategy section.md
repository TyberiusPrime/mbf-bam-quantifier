---
weight: 5
---

# Strategy section

```toml
[strategy] # optional, as are all keys within
    direction = 'forward'   # forward|reverse|ignore. Defaults to forward
    overlap = 'union'       # union|intersection_strict|intersection_non_empty. Defaults to union
    multi_region = 'count_both' # count_both|drop. Defaults to count_both
```

Controls how reads are assigned to regions.

(CamelCase values like `Forward` or `IntersectionStrict` are accepted as well.)

## direction

Which read orientation counts as 'correct' relative to the region's strand.

- `forward` - reads on the region's strand are correct, the others are counted as 'reverse'.
- `reverse` - reads on the opposite strand are correct (e.g. for dUTP libraries).
- `ignore` - unstranded. All hits are 'correct'
  (and `counts.tsv` has just one count column).

Regions without strand information ('.' in the GTF) count as correct in either orientation.

## overlap

Which regions does a read hit (modeled after HTSeq-count's modes)?

- `union` - every region that any aligned block of the read overlaps.
- `intersection_strict` - only regions that contain all aligned bases of the read.
- `intersection_non_empty` - regions that contain all aligned bases of the read, if there are any,
  otherwise every region overlapped.

## multi_region

What to do with reads hitting more than one region (after `overlap` has been applied).

- `count_both` - count the read in each region it hits.
- `drop` - don't count it at all.

Correct and reverse hits are considered separately.
