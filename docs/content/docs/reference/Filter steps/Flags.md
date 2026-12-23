---
weight: 13
---

# Flags

```toml
[[filter]]
    mode = 'flags'
    flags = 1024 # SAM flag bits, as an integer
    action = 'remove|keep_only' # see 'Filter steps' for details
```

Filter reads by arbitrary SAM flags.

A read matches if *all* bits given in `flags` are set (`read_flags & flags == flags`).
E.g. `flags = 1024` (0x400) matches PCR / optical duplicates.
