---
weight: 14
title: Min aligned length
---

# MinAlignedLength

```toml
[[filter]]
    mode = 'min_aligned_length' # or 'min_aligned_len'
    threshold = 25
    action = 'keep_only|remove' # see 'Filter steps' for details
```

Filter reads by the number of aligned bases.

The aligned length is the sum of the `M`, `=` and `X` CIGAR operations
(so soft clips, insertions, deletions and skips do not count).

A read matches if its aligned length is `>= threshold`,
so `action = 'keep_only'` keeps the reads that are at least `threshold` bases long.
