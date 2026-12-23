# Reproducibility Notes

## Software environment

- **R 4.5.1** (complete package list in `sessionInfo.txt`)
  - Core analysis packages: `igraph` 2.2.2, `Matrix` 1.7.3, `matrixStats` 1.5.0, `PCSF` 0.99.1, `dplyr` 1.2.0, `readr` 2.2.0, `stringr` 1.6.0, `tidyr` 1.3.2, `tibble` 3.3.1.
  - Panel plotting and image-handling packages: `ggplot2` 4.0.2, `ggrepel` 0.9.8, `ggalluvial` 0.12.6, `ggforce` 0.5.0, `graphlayouts` 1.2.3, `patchwork` 1.3.2, `cowplot` 1.2.0, `circlize` 0.4.17, `ragg` 1.5.2, `scales` 1.4.0, `grid` 4.5.1, `magick` 2.9.1 (used for manuscript multi-panel composition).
- **Python 3.14.3** (`requirements.txt`): `pandas` 2.3.3, `numpy` 2.4.3.

## STRING v12 association graphs

Retrieved via the STRING v12 REST API (`https://string-db.org/api`; Szklarczyk et al., 2023):

- *Bos taurus* (taxon 9913), combined score ≥700: retrieved 1 September 2026 (`02_processed_inputs/01_networks/01_host_string_network_700.tsv`).
- *Theileria annulata* (taxon 5874), combined score ≥400: retrieved 2 September 2026 (`02_processed_inputs/01_networks/02_parasite_string_network_400.tsv`).
- Functional protein descriptions for the 9,144 network nodes are cached in `02_processed_inputs/02_evidence/03_string_annotation_cache.tsv` (`node_id`, `annotation`, `species`). Ten host and seven parasite functional sets (`03_algorithm_tables/14_functional_module_membership.tsv`) are defined in `01_aligned_interface.R` by applying curated keyword rules to the STRING `annotation` descriptions (excluding sets with fewer than five proteins).

## Random seeds and locale collation

`01_aligned_interface.R` calls `Sys.setlocale("LC_COLLATE", "C")` at startup so that `tidyr::crossing()` pair-grid ordering is deterministic across operating systems and locales, reproducing all 29/352 supported module pairs identically.

| Step | Seed | Permutations |
|---|---|---|
| Two-sided convergence (host core, host relaxed, parasite core, parasite relaxed) | 20260903, 20260904, 20260905, 20260906 | 10,000 |
| Module proximity | 20260902 | 1,000 |
| Local-core convergence (`02_local_parasite_convergence.py`) | 20260902 | 10,000 |
| Label-permutation bridge control | 20260903 | 10,000 |
| Degree-preserving bridge rewiring control | 20260904 | 5,000 |
| Leiden community detection (host / parasite) | 20260905 / 20260906 | — |
| Network panel layouts (host, parasite, PCSF, atlas) | 20260903–20260906 | — |
