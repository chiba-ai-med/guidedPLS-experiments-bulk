# guidedPLS-experiments-bulk

[![DOI](https://zenodo.org/badge/github/1198430541.svg)](https://doi.org/10.5281/zenodo.25587093)

Benchmarking of guidedPLS and comparison methods (RBH-PLS, guided-PCA, PCA) on bulk RNA-seq data from parasite-host cross-species experiments.

This repository is one of four sibling repositories that together support a single manuscript on guided-PLS:

- [`chiba-ai-med/guidedPLS-experiments-sim`](https://github.com/chiba-ai-med/guidedPLS-experiments-sim) — simulation experiments
- [`chiba-ai-med/guidedPLS-experiments-bulk`](https://github.com/chiba-ai-med/guidedPLS-experiments-bulk) — **this repository** (bulk RNA-seq, parasite-host)
- [`chiba-ai-med/guidedPLS-experiments-sc`](https://github.com/chiba-ai-med/guidedPLS-experiments-sc) — single-cell multi-omics experiments
- [`chiba-ai-med/ImageRegistration-experiments3`](https://github.com/chiba-ai-med/ImageRegistration-experiments3) — image-registration experiments

## Overview

This pipeline evaluates cross-species factor analysis methods using two datasets:

- **Parasitism**: *Phtheirospermum japonicum* on *Arabidopsis thaliana* (NAIST)
- **Grafting**: *Phtheirospermum japonicum* on *Arabidopsis thaliana* (Kurotani et al., 2020)

The following four methods are compared:

| Method | Cross-species integration | Factor guidance |
|--------|--------------------------|-----------------|
| guided-PLS | Yes | Yes |
| RBH-PLS | Yes (1:1 orthologs only) | No |
| guided-PCA | No (within-species) | Yes |
| PCA | No (within-species) | No |

## Workflow

This workflow consists of 4 workflow modules as follows:

- **workflow/preprocess.smk**: Data preprocessing

- **workflow/analysis.smk**: Factor analysis (guided-PLS, RBH-PLS, guided-PCA, PCA) and DEG detection

- **workflow/evaluation.smk**: Gene set evaluation, factor specificity, and GO enrichment analysis

- **workflow/plot.smk**: Score scatter plots, DEG x Loading heatmaps, Sankey plots, and comparison plots

![](https://github.com/chiba-ai-med/guidedPLS-experiments-bulk/blob/main/plot/dag.png?raw=true)

## Requirements

- Bash: GNU bash
- Snakemake: >= 6.5.3
- Singularity: >= 3.8.0

Container image: `docker://koki/guidedpls-experiments:20230502`

## How to reproduce this workflow

### In Local Machine

```bash
snakemake -j 4 --use-singularity
```

### In Open Grid Engine

```bash
snakemake -j 32 --cluster qsub --latency-wait 600 --use-singularity
```

### In Slurm

```bash
snakemake -j 32 --cluster sbatch --latency-wait 600 --use-singularity
```

### Revision analyses (BIOINF-2026-2613)

Additional baselines (metadata-aggregated PCA, unit and LS projection, same formulation as guidedPLS-experiments-sim; metadata-guided CCA dropped in v2, archived in `output/revision/archive_v1_with_guided_cca`), leave-one-replicate-out sensitivity analysis and metadata granularity/imbalance analyses. Outputs go only to `output/*/revision/`, `output/revision/` and `plot/revision/`; existing outputs are protected with `ancient()`.

```bash
snakemake revision --use-singularity -j 8 --rerun-triggers mtime
```

Definitions and results: `plot/Figures/revision_bulk.md`.

### Final revision figures with guidedPLS 1.3.1 (Fig. 5d, granularity, category weights)

Verification of guidedPLS 1.3.1: `workflow/verify_v131.smk`, `docs/verify_guidedPLS_v1.3.1.md`. Final tables and figures built from it: `workflow/final_v131.smk`, outputs in `output/final_v131/` and `plot/Figures/final_v131/`, details in `docs/final_revision_v131.md`. Manuscript figure numbers vs file names: `plot/Figures/figure_index.md`.

**Regenerate Fig. 5d and the granularity / category-weight figures from the distributed CSVs only.** This needs no private data and no other output, only these 5 files of this repository:

- `src/final_v131/final_lib.R`
- `src/final_v131/13_plots.R`
- `output/final_v131/tables/fig5d_main.csv`
- `output/final_v131/tables/granularity_publication.csv`
- `output/final_v131/tables/category_contribution.csv`

```bash
# with the container of the original pipeline (R 4.3.0, ggplot2 3.4.2, patchwork 1.1.2)
singularity exec docker://koki/guidedpls-experiments:20230502 Rscript --vanilla src/final_v131/13_plots.R
# or through Snakemake
snakemake -s workflow/final_v131.smk --use-singularity -j 1 final_figures_from_csv
```

Outputs:

- `plot/Figures/final_v131/*.{png,pdf}`
- `output/final_v131/plotdata/`: the plotted values, read back from the figures and checked against the tables (`plotdata_check.csv`)

Checked on 2026-12-22 by running the command in an empty directory that contained only the 5 files above. All 10 PNGs and the plotted-value CSVs were byte-identical to the committed ones (the PDFs differ only in their timestamps).

**Full final workflow** (about 1 min after the verification outputs exist). The tests, tie diagnosis, label check and shared-library audit read the collaborator data below, so bind the real location of `data/naist` into the container:

```bash
N=$(readlink -f data/naist)
snakemake -s workflow/final_v131.smk --use-singularity --singularity-args "-B $N:$N" -j 2
```

### Files needed but not distributed

The RNA-seq data were provided by collaborators and are not public (see `plot/Figures/DataAvailability.md`). They are not part of this repository and will not be added.

| File(s) | Used by |
|---|---|
| `data/naist/filtered_At_tpm.csv`, `data/naist/filtered_Pj_tpm.csv`, `data/naist/counts_all.txt` | parasitism preprocessing (`src/preprocess_parasitism1.R`) |
| `data/naist/Kurotani2020_Datta/{At_TPM_Kurotani2020.txt, Pj-pep_TPM_Kurotani2020.txt, Kurotani_At_count_new.txt, Kurotani2020_count_Pj_pep.txt}` | grafting preprocessing (`src/preprocess_grafting.R`); raw reads: DDBJ DRA010010 |
| `data/naist/Tosend20211025/TAIR10_Pjv1_RBH2.txt` | RBH-PLS ortholog pairs (both data sets) |
| `data/naist/Tosend20211025/Wendrich2020/Procambium.csv` | procambium gene set (derived from Wendrich et al. 2020, Table S1) |
| `data/naist/At_GO.list`, `data/naist/Pj_GO.list` | GO enrichment |
| `data/parasitism1.RData`, `data/grafting.RData` | every analysis after preprocessing. Regenerated from the files above by `snakemake` (rule `preprocess`); gitignored |

- `data/naist` is expected to be a directory, or a symlink to it.
- Bind its real path into the container (`--singularity-args "-B ..."`), as in the commands above.
- Containers are pulled automatically: `docker://koki/guidedpls-experiments:20230502` and `docker://ghcr.io/rikenbit/guidedpls:e6c1678`.
- All results derived from these data are distributed as CSV / RData under `output/`. This includes the DEG tables and every value shown in the figures.

## License

Copyright (c) 2026 Koki Tsuyuzaki and Artificial Intelligence Medicine, released under the [MIT License](https://opensource.org/licenses/MIT).

## Authors

- Koki Tsuyuzaki
