# Erwinia Defense Systems & MGEs

Comparative analysis of *Erwinia* genomes from NCBI Datasets, pairing genome-level defense system profiling with viral/MGE identification and downstream R visualization.

## Roadmap at a Glance

| Stage | Step | Script | Main Output |
| :--- | :--- | :--- | :--- |
| 0 | NCBI genomes (`ncbi_dataset/data/`) | — | `GCA_*` assemblies |
| 1 | CheckM2 (genome quality) | `scripts/01_checkm2_qc.sh` | `results/checkm2_quality.tsv` |
| 2 | DefenseFinder (anti-phage systems) | `scripts/02_defensefinder.sh` | `results/defensefinder_summary.tsv` |
| 3 | geNomad (virus identification) | `scripts/03_genomad.sh` | `results/genomad_virus_summary.tsv` |
| 4 | CheckV (quality assessment) | `scripts/04_checkv.sh` | `results/checkv_quality_summary.tsv` |
| 5 | Downstream analysis & plots | `R/` | Figures & integrated tables |

## Workflow
![Workflow](docs/workflow.png)
