# Pipeline Execution Order and Table Provenance

Run all commands from the repository root directory:

1. **Core heterogeneous interface analysis** (generates 25 core tables in `03_algorithm_tables/`: RWR, global convergence, bridge controls, Leiden modules, all 352 module-proximity pairs, 18-run PCSF grid, axis algorithm support):
   ```bash
   Rscript --vanilla 01_scripts/01_interface_analysis/01_aligned_interface.R
   ```
2. **Parasite local-core convergence test** (generates `26_` and `27_` in `03_algorithm_tables/`: 19/35 degree-matched permutations within the parasite accessible layer):
   ```bash
   python 01_scripts/01_interface_analysis/02_local_parasite_convergence.py
   ```
3. **Panel plotting table assembly** (combines core outputs with the precomputed upstream enrichment, collapsed-axis, local-programme and buparvaquone summary tables in `03_algorithm_tables/` and `05_extra_tables/` to regenerate all 33 TSVs in `04_plot_data/`):
   ```bash
   Rscript --vanilla 01_scripts/02_build_figure_data.R
   ```
4. **Standalone panel figures** (28 panel scripts under `01_scripts/03_panels/`, writing PNG/PDF outputs to `06_panel_output/`):
   ```bash
   Rscript --vanilla 01_scripts/03_panels/01_figure_1/01_panel_a_included_studies.R
   ```
