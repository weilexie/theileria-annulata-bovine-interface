# *Theileria annulata*–bovine leukocyte interface: analysis scripts and panel datasets

Public analysis scripts, processed STRING v12 association graphs, curated bridge catalogues, derived algorithm tables and standalone panel plotting scripts supporting the manuscript:

*Integrated proteomics reveals complementary cellular state and effector contacts at the bovine Theileria annulata transformed-cell interface* (*Veterinary Parasitology*).

## Repository structure

```text
01_scripts/
  00_PIPELINE.md              # Execution order and table provenance
  01_interface_analysis/      # Core network integration, RWR, proximity, PCSF and local-core tests
  02_build_figure_data.R      # Builds formatted panel plotting TSVs from algorithm tables
  03_panels/                  # Standalone panel plotting scripts (Figures 1–5)
02_processed_inputs/
  01_networks/                # Processed STRING v12 graphs, mapped bridges and full 182-record literature catalogue
  02_evidence/                # Host recurrence, parasite accessibility and STRING annotation cache
  03_id_map/                  # Species identifier maps and bovine UniProt gene-symbol map
  04_inventory/               # Public dataset inventory (Supplementary Table S1)
03_algorithm_tables/          # Derived algorithm outputs (indexed in 00_INDEX.md)
04_plot_data/                 # Panel plotting datasets (01_figure_1 to 05_figure_5)
05_extra_tables/              # Module display names and buparvaquone reversal summaries
06_panel_output/              # Created automatically when panel scripts are run
```

Journal multi-panel page-composition scripts and raw mass-spectrometry files (available via PRIDE/MassIVE accessions in `02_processed_inputs/04_inventory/01_dataset_inventory.tsv`) are excluded. Core network propagation, convergence, bridge-control, Leiden-module, module-proximity, 18-run PCSF and local-core calculations (`27` core tables), panel plotting datasets (`33` TSVs) and all `28` individual figure panels are directly reproducible from the commands below; upstream STRING enrichment exports, axis-collapsing summaries and buparvaquone phosphosite summaries are provided as precomputed tables in `03_algorithm_tables/` and `05_extra_tables/`.

## Reproduction steps

Run from the repository root:

```bash
Rscript --vanilla 01_scripts/01_interface_analysis/01_aligned_interface.R
python 01_scripts/01_interface_analysis/02_local_parasite_convergence.py
Rscript --vanilla 01_scripts/02_build_figure_data.R
Rscript --vanilla 01_scripts/03_panels/01_figure_1/01_panel_a_included_studies.R
```

## Key expected verification counts

- Heterogeneous network: 9,144 nodes and 172,811 edges (7,623 host, 1,521 parasite, 13 primary curated bridges).
- Independent host-state scaffold: 968 proteins; parasite accessible local core: 19/35 (*z* = 4.66, empirical *P* = 0.0001).
- Global two-sided RWR convergence: host *P* = 0.0001, parasite *P* = 0.2973, joint *P* = 0.0001; single-source recruited proteins: 234 (206 host, 28 parasite).
- Bridge-weighted controls: matched-label direct *P* = 0.0100, matched-label diffusion *P* = 0.0524, degree-preserving rewiring direct *P* = 0.0742, rewiring diffusion *P* = 0.3413.
- Supported host–parasite module pairs: 29/352 across five descriptive programme groups (`03_algorithm_tables/22_module_proximity_all_pairs.tsv` stores all 352 tested pairs).
- PCSF parameter grid: 18/18 successful runs; persistent backbone (frequency ≥0.50): 104 proteins and 95 edges (98 proteins present in all 18 runs).
- Retained interface atlas: 122 proteins and 105 edges across 11 retained biological axes (3 core, 8 extended) and 4 functional families; 1 context-only record (p104–CLASP1).

Software versions, random seeds and STRING retrieval dates are documented in `00_REPRODUCIBILITY.md`, `sessionInfo.txt` and `requirements.txt`.
