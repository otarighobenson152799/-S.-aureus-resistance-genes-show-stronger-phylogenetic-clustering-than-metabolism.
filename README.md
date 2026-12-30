[![DOI](https://zenodo.org)](https://doi.org)

# Comparative Genomics, Resistome Architecture, and Genome-Scale Metabolic Modeling of 3,699 *Staphylococcus aureus* Genomes

Code, metadata manifests, and figure generation scripts accompanying our comparative genomics study of **3,699 quality-filtered complete *Staphylococcus aureus* genomes** (1,699 MRSA [`1,690 mecA+`, `9 mecC+`] and 2,000 MSSA), investigating clonal complex (CC) population structure, SCC*mec* co-selection, phylogenetic signal, and lineage-specific metabolic adaptations (including hospital-lineage lactate utilization).

## Repository Structure

- `analysis/` — Upstream bioinformatics, comparative genomics, resistome/SCC*mec* screening, CarveMe flux balance analysis (FBA), phylogenetic signal (Fritz–Purvis *D*), and clonal-complex-adjusted statistical modeling scripts (`Python` and `R`).
- `Scripts/` — Modular manuscript figure and supplementary table generation package (`panels/`, `supplementary/`, `tables/`, `masters/`, `_panel_runner.py`, and `panel_config.json`). See [`Scripts/README.md`](Scripts/README.md) for detailed usage.
- `figures/source_data/` — Processed source data tables underlying Figures 1–5 and Supplementary Figures.
- `metadata/` — Quality-filtered 3,699-genome assembly accession manifest, clonal complex / `mec` status metadata, and AMRFinderPlus presence/absence matrices.
- `Panel_INDEX.csv` & `Supplementary_INDEX.csv` — Complete mapping between manuscript panels/tables and their exact entry scripts.

## Quick Start

### 1. Install Dependencies
```bash
pip install -r requirements.txt
```
*(R scripts additionally require `ape`, `phytools`, `caper`, `dplyr`, and `ggplot2`.)*

### 2. Regenerate Any Manuscript Panel
```bash
export SAUREUS_ROOT=\$(pwd)
python "Scripts/panels/Figure 2A_Reaction divergence after CC adjustment.py"
```

## Data Availability

- **Raw Genome Assemblies:** All 3,699 complete assemblies are publicly available from NCBI RefSeq/GenBank using the assembly accessions (`GCF_...` / `GCA_...`) listed in `metadata/figure3_population_metadata_3699.csv` and `metadata/figure1_genome_quality_data.csv`.
- **Processed Source Data:** Included directly under `figures/source_data/` and `metadata/` so all statistical summaries and manuscript figures can be reproduced offline without re-downloading multi-hundred-gigabyte genome archives.

## Citation

Otarigho, B. (2026). *Comparative genomics, resistome, and genome-scale metabolic modeling of 3,699 Staphylococcus aureus genomes* (v1.0.2). Zenodo. https://doi.org