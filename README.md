# Netrin-1 epigenetic regulation drives tumor cell plasticity and aggressiveness — Xenium analysis

Analysis code for the Xenium in situ spatial transcriptomics data in:

> **Netrin-1 epigenetic regulation drives tumor cell plasticity and aggressiveness.** Braissand *et al.* (under review), 2026.

The notebooks process 10x Genomics Xenium data from a mouse model of synovial sarcoma (SyS), compare tumours treated with
**NP137** with untreated controls (**CTRL**), and produce Figure 5 and Supplementary Figures 7–8.

---

## Study design

| Section (code) | Slide | Sample no. | ID in figures | Group | Used |
|---|---|---|---|---|---|
| lame1-1 | 1 | 233251 | 3323 | NP137 | ✅ |
| lame1-2 | 1 | 233246 | 3320 | CTRL | ✅ |
| lame1-3 | 1 | 233243 | 3318 | CTRL | ✗ outlier |
| lame1-4 | 1 | 233242 | 3317 | NP137 | ✅ |
| lame2-1 | 2 | 233252 | 3324 | CTRL | ✅ |
| lame2-2 | 2 | 233249 | 3322 | CTRL | ✅ |
| lame2-3 | 2 | 233248 | 3321 | NP137 | ✗ outlier |
| lame2-4 | 2 | 233245 | 3319 | NP137 | ✅ |

The final analysis uses **3 CTRL tumours (3320, 3322, 3324) and 3 NP137 tumours (3317, 3319, 3323)**.
In the code, samples are named `<section>_<group>` (e.g. `lame1-2_CTRL`). All statistical comparisons are made at the
sample level: cell-level values are averaged per sample, then the groups are compared.

---

## Analysis overview

```
Xenium output (8 sections)
  │
  ├─ 01  QC (5-MAD filtering per sample) → normalisation
  │      BANKSY λ = 0.2 (cell types) → Harmony
  │        └─ scripts/run_banksy_clustering.py --lam 0.2  (Leiden)
  │      → label transfer → first annotation
  ├─ 02  TME re-clustering → immune split by marker counts → anno_refined / anno_final
  ├─ 03  EMT / stemness gene scores (SyS cells) → SyS_only_repeat.h5ad
  ├─ 04  scVI + CellCharter niches (k = 12); Xenium Explorer label files
  ├─ 05  broad annotation anno_broad_SyS (SyS sub-types collapsed)                   (Supp. 7A–B)
  ├─ 06  BANKSY λ = 0.8 (spatial domains) → Harmony
  │        └─ scripts/run_banksy_clustering.py --lam 0.8  (Leiden)
  │      → named domains
  ├─ 07  Figures: UMAP, EMT / stemness statistics, neighbourhood enrichment       (Fig. 5, Supp. 7C, 8)
  └─ 08  Figures: spatial domains, CellCharter enrichment, Ripley's L
```

Key methods

- **QC:** per-sample outlier removal at 5 median absolute deviations (MADs) on log1p total counts and log1p genes detected.
  Genes are kept if detected in ≥ 5 cells. Library-size normalisation, then log1p.
- **Cell typing:** BANKSY (λ = 0.2, 15 spatial neighbours, scaled-Gaussian weights, first-order azimuthal Gabor filter),
  20 PCs, Harmony by sample, then Leiden clustering with `run_Leiden_partition` (25 nearest neighbours, resolution 0.5, seed 1234). TME cells are re-clustered from raw counts, and lymphocytes are split into
  B, CD4 T, CD8 T and mast cells using raw marker counts (≥ 3 counts of any marker; ≥ 4 for mast cells).
- **EMT / stemness scores:** SyS cells re-normalised to their own median library size, then `scanpy.tl.score_genes`
  (stemness: *Cd44, Nes, Ngfr, Pdgfra, Lif*; EMT: 28 genes, listed in notebook 03). For the tissue maps, scores are
  averaged over each cell's 30 nearest neighbours.
- **Spatial domains:** BANKSY with λ = 0.8, the same settings otherwise, Leiden resolution 0.1.
- **CellCharter niches** (comparison): scVI latent space aggregated over 3 Delaunay neighbourhood layers, then
  `ClusterAutoK`, with k = 12 chosen by stability.
- **Neighbourhood enrichment:** squidpy `nhood_enrichment` per sample on a 50 µm radius graph. For each target cell
  type, the z-scores are min-max normalised within each sample, then CTRL and NP137 are compared with Student's t-test.
- **Domain-level enrichment:** CellCharter `enrichment`, `nhood_enrichment` and `diff_nhood_enrichment`.
- **Clustering of single cell types:** Ripley's L (squidpy) for r ≤ 50 µm. The area under L(r) − r is compared with
  Welch's t-test.

---

## Repository layout

```
.
├── README.md
├── LICENSE
├── environment/            package lists for the two Jupyter kernels
├── scripts/
│   └── run_banksy_clustering.py   BANKSY Leiden clustering (run outside Jupyter)
├── src/
│   ├── config.py           all paths, sample sheet, colours  ← edit PROJECT_DIR here
│   └── sys_helpers.py      shared functions (QC, BANKSY wrappers, statistics, plots)
└── notebooks/              run in numerical order; each starts with a header giving kernel, inputs and outputs
    ├── 01_QC_BANKSY_celltype_annotation.ipynb
    ├── 02_TME_subclustering_final_annotation.ipynb
    ├── 03_gene_scoring_EMT_stemness.ipynb
    ├── 04_CellCharter_niches.ipynb
    ├── 05_broad_annotation_SuppFig7AB.ipynb
    ├── 06_BANKSY_spatial_domains.ipynb
    ├── 07_figures_celltypes_scores_nhood.ipynb
    └── 08_figures_spatial_domains.ipynb
```

All notebooks are the final versions used for the manuscript. Exploratory analyses that are not reported in the paper
were removed when the code was tidied.

---

## Figure panels → code

| Panel | Notebook / section | Output |
|---|---|---|
| Fig. 5D — UMAP of cell types | 07 §1 | `umap_anno_broad_SyS.pdf` |
| Fig. 5E — global EMT and stemness scores | 07 §3 | `stemness_emt_sample_level_scores.pdf`, `stemness_emt_sample_level_stats.csv` |
| Fig. 5F — EMT score by SyS sub-type, spatial maps | 07 §4 | `anno_broad_SyS_emt_score_by_subtype.pdf`, `<sample>_score_emt_smoothed.pdf` |
| Fig. 5G — LT CD8+ neighbourhood shift | 07 §5 | `NhoodShift_NP137vsCTRL_CD8T.pdf` |
| Fig. 5H — LT CD8+ vs SyS epithelial | 07 §5 | `MinMax_Normalised_NP137vsCTRL_CD8T_SyS_only.pdf` |
| Fig. 5H, Supp. Fig. 8D — tissue images | Xenium Explorer, with label files from 04 | `<sample_ID>_anno_final_for_xenium.csv` |
| Supp. Fig. 7A — marker dot plot | 05 §2 | `Dotplot_gene_expression_broad_SyS.pdf` |
| Supp. Fig. 7B — cell types on tissue | 05 §3 | `cellularmakeup_<sample_ID>.pdf` |
| Supp. Fig. 7C — stemness score by sub-type, spatial maps | 07 §4 | `anno_broad_SyS_stemness_score_by_subtype.pdf`, `<sample>_score_stem_smoothed.pdf` |
| Supp. Fig. 8A — LT CD8+ interaction enrichment | 07 §5 | `MinMax_Normalised_NP137vsCTRL_CD8T.pdf` |
| Supp. Fig. 8B — TAM Ms4a7+ neighbourhood shift | 07 §5 | `NhoodShift_NP137vsCTRL_Ms4a7+TAM.pdf` |
| Supp. Fig. 8C — SyS mesenchymal vs TAM subsets | 07 §5 | `nhood_enrichment_minmax_per_sample.csv` |

The statistics behind every neighbourhood panel are in `nhood_enrichment_minmax_stats.csv`. Final layout, axis styling and
label wording were done when the figures were assembled.

### Cell-type labels: code → figure

| `anno_broad_SyS` (code) | Figure label |
|---|---|
| SyS | SyS mesenchymal |
| SyS: Epithelial | SyS epithelial |
| Mixed Myofibroblast and SyS | Mixed myofibroblast/SyS |
| TME: Pi16+_Ccdc80+ CAFs | CAF *Pi16*+/*Ccdc80*+ |
| TME: Thbs4+ CAFs | CAF *Thbs4*+ |
| TME: Pan_Immune | Pan immune |
| TME: B | LB |
| TME: CD4 T | LT *Cd4*+ |
| TME: CD8 T | LT *Cd8*+ |
| TME: Antigen-presenting Myeloid | Antigen presenting myeloid |
| TME: Ccl9+ TAMs | TAM *Ccl9*+ |
| TME: Ms4a7+ TAMs | TAM *Ms4a7*+ |
| TME: Mast | Mast cell |
| Mixed Skeletal Muscle & TAMs | Mixed skeletal muscle/TAM |
| TME: Endothelial | Endothelial |
| TME: LECs | Lymphatic endothelial |
| TME: Mural | Mural |
| Mixed Skeletal Muscle & Endothelial | Mixed endothelial/skeletal muscle |
| TME: Adipocytes | Adipocytes |
| TME: Schwann | Schwann |
| Host Skeletal Muscle | Skeletal muscle |

---

## Requirements

The notebooks were run on a Linux VM with two Jupyter kernels:

| Kernel | Notebooks | Main packages |
|---|---|---|
| `xenium.prime` | 01, 02, 03, 06 | scanpy, squidpy, anndata, pybanksy (`banksy`, `banksy_utils`), harmonypy, umap-learn |
| `cellcharter-env` | 04, 05, 07, 08 | scanpy, squidpy, cellcharter, scvi-tools, lightning, statsmodels, seaborn |

Exact package versions are in [`environment/`](environment/) (Python 3.12.13; BANKSY installed from GitHub at commit
`43e2d69`). To recreate a kernel:

```bash
conda env create -f environment/xenium.prime_environment.yml
conda activate xenium.prime
python -m ipykernel install --user --name xenium.prime
```

## Running the analysis

1. Download the Xenium output folders (see *Data availability*).
2. Set `PROJECT_DIR` in `src/config.py`, or export it:
   ```bash
   export SYS_XENIUM_DIR=/path/to/Xenium_Synovial_sarcoma
   ```
   The raw data are expected in `$SYS_XENIUM_DIR/data/10xdata/20251004__170640__braissand/<section folders>`.
3. Run in this order (notebooks from the `notebooks/` folder, the script from the repository root):

   | Step | Run |
   |---|---|
   | 1 | `01` §1–4 |
   | 2 | `python scripts/run_banksy_clustering.py --lam 0.2` |
   | 3 | `01` §6–7, then `02` → `03` → `04` → `05` |
   | 4 | `06` §1–3 |
   | 5 | `python scripts/run_banksy_clustering.py --lam 0.8` |
   | 6 | `06` §5–7, then `07`, `08` |

   Each step writes the intermediate files that the next one reads, and the file names are defined in `config.py`.

Random seeds are fixed (`SEED = 36` for the `xenium.prime` notebooks, `33` for the `cellcharter-env` notebooks; gene scores use seeds 0 and 2244 with single-threaded BLAS; plus explicit seeds for UMAP, neighbourhood
enrichment and Ripley's L). BANKSY and Leiden results can still vary slightly between package versions.

## Data availability

Raw and processed Xenium data are available from the NCBI Gene Expression Omnibus (GEO) under accession
[**GSE349644**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE349644).
Per-sample count matrices with coordinates and cell-type labels are written by notebook 07 §6.

## Citation

If you use this code, please cite the manuscript above.

## License

MIT — see [LICENSE](LICENSE).
