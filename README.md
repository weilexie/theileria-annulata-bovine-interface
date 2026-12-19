# *Theileria annulata*–bovine leukocyte interface: analysis scripts and panel datasets

Public analysis scripts, processed STRING v12 association graphs, derived algorithm tables and panel plotting datasets supporting the manuscript:

*Integrated proteomics reveals complementary cellular state and effector contacts at the bovine Theileria annulata transformed-cell interface* (*Veterinary Parasitology*).

## Repository structure

```text
01_scripts/
  00_PIPELINE.md              # Execution order and verification checks
  01_interface_analysis/      # Core network integration, RWR, proximity, PCSF and local-core tests
  02_build_figure_data.R      # Builds formatted panel plotting TSVs from algorithm tables
  03_panels/                  # Standalone panel plotting scripts (Figures 1–5)
02_processed_inputs/
  01_networks/                # Processed STRING v12 graphs and mapped curated bridges
  02_evidence/                # Host recurrence and parasite accessibility evidence tables
  03_id_map/                  # Species identifier maps and annotation cache
  04_inventory/               # Public dataset inventory (Supplementary Table S1)
03_algorithm_tables/          # Derived algorithm outputs (indexed in 00_INDEX.md)
04_plot_data/                 # Panel plotting datasets (01_figure_1 to 05_figure_5)
05_extra_tables/              # Module display names and buparvaquone reversal summaries
06_panel_output/              # Created automatically when panel scripts are run
```

Journal multi-panel page-composition scripts are excluded; all scientific computations and individual figure panels are reproducible directly from the files above.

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
- Supported host–parasite module pairs: 29/352 across five descriptive programme groups.
- PCSF parameter grid: 18/18 successful runs; persistent backbone (frequency ≥0.50): 104 proteins and 95 edges (98 proteins present in all 18 runs).
- Retained interface atlas: 122 proteins and 105 edges across 11 retained biological axes (3 core, 8 extended) and 4 functional families; 1 context-only record (p104–CLASP1).

Software versions, random seeds and STRING retrieval dates are documented in `00_REPRODUCIBILITY.md`, `sessionInfo.txt` and `requirements.txt`.
