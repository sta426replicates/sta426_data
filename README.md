# sta426_data

Omnibenchmark **data** module for the STA426 replicate benchmark.

Loads the Schurch et al. (2016) *S. cerevisiae* wild-type vs *Δsnf2* RNA-seq count
matrix from the Bioconductor package
[HighlyReplicatedRNASeq](https://bioconductor.org/packages/HighlyReplicatedRNASeq)
(`Schurch16()`, ExperimentHub record EH3315; source
[bartongroup/profDGE48](https://github.com/bartongroup/profDGE48)).
The package ships 7,126 genes × 86 samples (42 WT, 44 snf2).

## Interface

```
run.R --output_dir DIR --name ID [--output ID=PATH ...]
```

Each output goes to the path given as `--output ID=PATH` (passed by omnibenchmark
from api 0.8.0), or to its default file name in `--output_dir`. This needs
`optparse` >= 1.8.2.

| Output | Format |
|---|---|
| `counts.tsv.gz` | tab-separated; first column `gene`, then one column per sample; raw integer counts |
| `coldata.tsv` | tab-separated; `sample`, `condition` (`WT` or `snf2`), `replicate` |

The data are downloaded from ExperimentHub on first use and cached, so the first
run needs network access.

## Environment

R with `HighlyReplicatedRNASeq`, `SummarizedExperiment` and `optparse`
(`envs/r_data.yaml` in the benchmark repository).
