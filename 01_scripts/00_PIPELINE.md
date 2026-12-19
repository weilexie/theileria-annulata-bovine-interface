# Pipeline Execution Order

Run all commands from the repository root directory:

1. **Core heterogeneous interface analysis** (RWR, global convergence, bridge controls, Leiden modules, module proximity, 18-run PCSF grid, axis consensus):
   ```bash
   Rscript --vanilla 01_scripts/01_interface_analysis/01_aligned_interface.R
   ```
2. **Parasite local-core convergence test** (19/35 degree-matched permutations within the parasite accessible layer):
   ```bash
   python 01_scripts/01_interface_analysis/02_local_parasite_convergence.py
   ```
3. **Panel plotting table assembly** (transforms `03_algorithm_tables/` into `04_plot_data/`):
   ```bash
   Rscript --vanilla 01_scripts/02_build_figure_data.R
   ```
4. **Individual panel figures** (writes standalone PNG/PDF panels to `06_panel_output/`):
   ```bash
   Rscript --vanilla 01_scripts/03_panels/01_figure_1/01_panel_a_included_studies.R
   ```
