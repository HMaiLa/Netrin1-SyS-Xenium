# Earlier notebooks

**Status: earlier versions.** These notebooks are kept only because they create intermediate objects that the
updated notebooks (`../0*.ipynb`) read. They are **not** the final analyses reported in the manuscript. Where an earlier
notebook overlaps with an updated one, the updated notebook takes precedence.

Run them after notebook 02 and before notebook 03, in this order:

| Notebook | Kernel | Creates | Read by |
|---|---|---|---|
| `E1_gene_scoring_EMT_stemness.ipynb` | `xenium.prime` | `SyS_only_repeat.h5ad`: SyS cells with `stemness_score`, `emt_score` and smoothed versions. Also renames `SyS: Biphasic` → `SyS: Epithelial` | 04 |
| `E2_CellCharter_niches.ipynb` | `cellcharter-env` | `..._wBanksyLabel_cellcharter.h5ad` (scVI, CellCharter k = 12 niches). Renames `SyS: Myofibroblastic` → `Mixed Myofibroblast and SyS`. Writes the Xenium Explorer label files | 03, 04, 05 |
| `E3_broad_annotation_SuppFig7AB.ipynb` | `cellcharter-env` | `anno_broad_SyS` (SyS sub-types collapsed into `SyS`) and its colours, added to `..._cellcharter.h5ad`. Renames two niches (`Lymphoid Aggregates`, `CAFs-enriched Niche`). Also makes the Supp. Fig. 7A dot plot and the 7B tissue maps | 03, 04, 05 |

What was left out of the originals
- **E1:** Welch and Mann–Whitney alternatives; a repeat with per-sample normalisation (`SyS_only_repeat_persamplenorm.h5ad`,
  not used downstream); and exploratory EMT/stemness tertile and median "double-high" analyses, including *Ntn1* and
  receptor expression in double-high cells.
- **E3** (from `Refined_analysis.ipynb` and `Plotting_Aug26.ipynb`): plots that notebook 04 now makes (UMAP, compositions, score statistics,
  neighbourhood enrichment) and CellCharter niche plots.
- **E2:** k = 5 and k = 9 solutions; niche-level and cell-level neighbourhood-enrichment exploration (the final versions
  are in notebooks 04 and 05).

The BANKSY clustering runs are in [`../../scripts/run_banksy_clustering.py`](../../scripts/run_banksy_clustering.py).
