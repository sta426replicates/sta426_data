# sta426_data

Omnibenchmark **data** module for the STA426 replicate benchmark: one repository,
one script per dataset. Each script fetches its dataset and writes it in the format
that the truth, subsample and de stages share.

| Entrypoint | Organism, tissue | `control` | `case` | Source |
|---|---|---|---|---|
| `schurch2016` | *S. cerevisiae* | 42 wild type | 44 *Δsnf2* | Bioconductor `HighlyReplicatedRNASeq` (EH3315) |
| `ipf` | human lung | 103 controls | 103 idiopathic pulmonary fibrosis | GEO GSE150910 |
| `psoriasis` | human skin | 82 normal | 92 lesional psoriatic | recount3 SRP035988 (GSE54456) |
| `kirc` | human kidney | 72 adjacent normal | 72 clear cell carcinoma | recount3 TCGA-KIRC |

- `ipf` leaves out the study's third group, chronic hypersensitivity pneumonitis.
- `psoriasis` sums sequencing runs that belong to the same sample.
- `kirc` uses every normal sample, and tumours only from patients without one, so the
  two groups share no patients. Tumours are drawn down to 72 with a fixed seed.

## Interface

```
<entrypoint>.R --output_dir DIR --name ID [--output ID=PATH ...]
```

Each output goes to the path given as `--output ID=PATH` (passed by omnibenchmark
from api 0.8.0), or to its default file name in `--output_dir`. This needs
`optparse` >= 1.8.2.

| Output | Format |
|---|---|
| `counts.tsv.gz` | tab-separated; first column `gene`, then one column per sample; raw integer counts |
| `coldata.tsv` | tab-separated; `sample`, `condition` (`control` or `case`), `replicate`, `group` (the dataset's own label) |

Fold changes downstream are always case / control. All data are downloaded, so every
script needs network access. The human files are checked against a stored md5.

## Add a dataset

1. Write `<dataset>.R`: source `R/common.R` (and `R/recount3.R` for recount3 data), call
   `parse_data_args()`, get a gene x sample matrix of raw counts, and finish with
   `write_dataset()`, which checks and writes both outputs.
2. List it in `omnibenchmark.yaml`. Ids may only contain letters, digits and underscores.
3. Add a module with that entrypoint to the `data` stage in the benchmark repository.

Both groups need more samples than the largest subsample size in the benchmark, and no
individual should appear in both, because the methods are run unpaired.

## Environment

R with `HighlyReplicatedRNASeq`, `SummarizedExperiment`, `data.table` and `optparse`
(`envs/r_data.yaml` in the benchmark repository).
