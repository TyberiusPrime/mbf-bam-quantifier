---
weight: 2
---
# Command line interface

```
mbf-bam-quantifier <input.toml>
mbf-bam-quantifier --version # print version and exit
mbf-bam-quantifier --help    # print usage and exit
```

mbf-bam-quantifier is not parameterized via command line arguments, but via a
[TOML file](../toml.md). The first argument is the path to the TOML file.

Unknown keys in the TOML are an error (except within filters, see there).

Set `RUST_LOG=info` for more logging.

