---
weight: 12
---

# Multimapper

```toml
[[filter]]
    mode = 'multimapper'
    action = 'remove|keep_only' # see 'Filter steps' for details
```


Filter reads based on wether they have just one alignment,
or multiple.

Based on their 'NH' tag being equal to 1.

NH = "Number of reported alignments that contain the query in the current record""


 
