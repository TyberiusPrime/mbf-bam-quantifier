---
weight: 15
title: UMI homopolymer
---


# UMIHomopolymer

```toml
[[filter]]
    mode = 'umi_homopolymer'
    action = 'remove|keep_only' # see 'Filter steps' for details
```

Filter reads whose UMI consists of only one base. E.g. 'AAAAA', 'TTTTT', 'GGGGG', 'CCCCC'.


