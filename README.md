# Erwinia Defense Systems & MGEs

Comparative genomics workflow for *Erwinia* assemblies (`ncbi_dataset/data/GCA_*`), pairing genome quality control, anti-phage defense profiling, plasmid and mobile genetic element (MGE) characterization, viral/phage clustering, and downstream R analysis.

## Workflow

![Workflow](doc/workflow%20diagram.jpeg)

## Roadmap at a Glance

| Stage | Track | Tool / Step | Role in Workflow | Script | Key Outputs |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 0 | Input | **NCBI Database** | *Erwinia* genome assemblies | — | `ncbi_dataset/data/GCA_*` |
| 1 | Genome QC | **CheckM2** | Completeness & contamination filtering | `scripts/01_checkm2_qc.sh` | Quality table & QC-passed genome list |
| 2a | Defense | **DefenseFinder** | Anti-phage defense system detection | `scripts/02_defensefinder.sh` | Defense system hit tables |
| 2b | Plasmids | **Plasmid finders** | Plasmid identification (e.g., geNomad plasmid calls, PlasmidFinder, Platon) | `scripts/03_plasmids.sh` | Plasmid contigs & summary table |
| 2c | MGE Functions | **mobileOG-db** | Integrases, transposases, conjugation & MGE functions | `scripts/04_mobileog.sh` | Annotated MGE functional tables |
| 3 | Viral / Phage | **geNomad** | Virus / provirus & MGE screening | `scripts/05_genomad.sh` | Candidate viral sequences & taxonomy |
| 4 | Viral QC | **CheckV** | Viral completeness, host trimming & quality tiers | `scripts/06_checkv.sh` | Quality summary & filtered viral set |
| 5 | Viral Taxonomy | **vConTACT3** | Viral OTUs (vOTUs) & viral clusters (VCs) | `scripts/07_vcontact3.sh` | Network clusters & vOTU assignments |
| 6 | Integration | **R Analysis** | Cross-table synthesis, stats & figures | `R/*.R` | Summary tables & figures, Statistics (p-value)|

## Repository Layout

```text
erwinia-defense-systems-mge/
├── README.md
├── docs/
│   └── workflow.png
├── envs/
│   ├── checkm2.yml
│   ├── defensefinder.yml
│   ├── mobileog.yml
│   ├── genomad.yml
│   ├── checkv.yml
│   └── vcontact3.yml
├── scripts/
│   ├── 01_checkm2_qc.sh
│   ├── 02_defensefinder.sh
│   ├── 03_plasmids.sh
│   ├── 04_mobileog.sh
│   ├── 05_genomad.sh
│   ├── 06_checkv.sh
│   └── 07_vcontact3.sh
├── R/
├── results/
└── ncbi_dataset/data/


