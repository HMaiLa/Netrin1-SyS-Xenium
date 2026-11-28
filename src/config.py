"""Project-wide settings shared by all notebooks.

Edit PROJECT_DIR (or set the SYS_XENIUM_DIR environment variable) to point at
your copy of the data. Every other path is derived from it.
"""
import os
from pathlib import Path

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_DIR = Path(os.environ.get("SYS_XENIUM_DIR", "/pvol/Projects/Xenium_Synovial_sarcoma"))

# Xenium Onboard Analysis output: one sub-folder per slide/section (lameX-Y)
RAW_DIR = PROJECT_DIR / "data" / "10xdata" / "20251004__170640__braissand"

OUTPUT_DIR = PROJECT_DIR / "output"                       # h5ad / pkl / csv intermediates
BANKSY_CELLTYPE_DIR = OUTPUT_DIR / "Banksy_matrix_sample_h5ad"        # per-sample BANKSY matrices, lambda = 0.2
BANKSY_NICHE_DIR = OUTPUT_DIR / "Banksy_matrix_sample_h5ad_niche"     # per-sample BANKSY matrices, lambda = 0.8
COUNTS_EXPORT_DIR = OUTPUT_DIR / "counts"                 # per-sample count matrices for data deposition

FIG_DIR = PROJECT_DIR / "analysis" / "figures_Sep26"                          # notebooks 05, 07
FIG_DIR_SPATIAL_DOMAIN = PROJECT_DIR / "analysis" / "figures_BANKSY_spatialdomain"  # notebooks 06, 08

# ---------------------------------------------------------------------------
# Intermediate files (names as used for the manuscript)
# ---------------------------------------------------------------------------
H5AD_EXPR_FILTERED = OUTPUT_DIR / "adata_expr_filtered_normalized.h5ad"                       # 01
H5AD_EXPR_BANKSY = OUTPUT_DIR / "adata_expr_filtered_normalized_wBanksyLabel.h5ad"            # 01 -> 02, 03, 04
H5AD_TME = OUTPUT_DIR / "tme_subsets.h5ad"                                                    # 02
H5AD_EXPR_CELLCHARTER = OUTPUT_DIR / "adata_expr_filtered_normalized_wBanksyLabel_cellcharter.h5ad"  # 04, 05 -> 06, 07
H5AD_EXPR_DOMAIN = OUTPUT_DIR / "adata_expr_filtered_normalized_wBanksyLabel_wSpatialDomain.h5ad"    # 06 -> 08
H5AD_SYS_SCORES = OUTPUT_DIR / "SyS_only_repeat.h5ad"                                         # 03 -> 07

# BANKSY, lambda = 0.2 (cell typing)
H5AD_BANKSY_CONCAT = OUTPUT_DIR / "adata_banksy_concat_20260803.h5ad"
H5AD_BANKSY_HARMONY = OUTPUT_DIR / "adata_banksy_samples_wHarmony_20260803.h5ad"
PKL_BANKSY_CLUSTERS = OUTPUT_DIR / "BANKSY_leiden_harmony_samples_nn25.pkl"

# BANKSY, lambda = 0.8 (spatial domains)
H5AD_BANKSY_NICHE_CONCAT = OUTPUT_DIR / "adata_banksy_concat_20260807.h5ad"
H5AD_BANKSY_NICHE_HARMONY = OUTPUT_DIR / "adata_banksy_samples_wHarmony_20260907.h5ad"
PKL_BANKSY_NICHE_CLUSTERS = OUTPUT_DIR / "BANKSY_leiden_harmony_samples_nn25_niche_repeat.pkl"

# ---------------------------------------------------------------------------
# Samples
# ---------------------------------------------------------------------------
SEED = 36

SAMPLE_TO_GROUP = {
    "lame1-1": "NP137",
    "lame1-2": "CTRL",
    "lame1-3": "CTRL",
    "lame1-4": "NP137",
    "lame2-1": "CTRL",
    "lame2-2": "CTRL",
    "lame2-3": "NP137",
    "lame2-4": "NP137",
}

# Tumour IDs shown in the manuscript figures
SAMPLE_TO_FIGURE_ID = {
    "lame1-1": "3323",
    "lame1-2": "3320",
    "lame1-3": "3318",
    "lame1-4": "3317",
    "lame2-1": "3324",
    "lame2-2": "3322",
    "lame2-3": "3321",
    "lame2-4": "3319",
}

# Sections excluded from all downstream analysis (outliers; see notebook 01)
OUTLIER_SAMPLES = ["lame1-3", "lame2-3"]

# sample_ID = "<section>_<group>", in plotting order
SAMPLE_ORDER = [
    "lame1-2_CTRL", "lame2-1_CTRL", "lame2-2_CTRL",
    "lame1-1_NP137", "lame1-4_NP137", "lame2-4_NP137",
]

# ---------------------------------------------------------------------------
# Colours
# ---------------------------------------------------------------------------
GROUP_COLORS = {"CTRL": "#6BAED6", "NP137": "#7A0177"}

NICHE_PALETTE = {
    "Tumour Core": "#023fa5",
    "Host Skeletal Muscle": "#B3B3B3",
    "SyS-CAF Boundary": "#17becf",
    "SyS: Epithelial Enriched": "#01665E",
    "Tumour with Infiltrating Immune": "#e377c2",
    "Vasculature Niche": "#B3446C",
    "Perineural Immune Niche": "#FCC5C0",
    "CAF and TAM-enriched": "#C7EAE5",
    "Lymphoid-enriched Niche": "#67001F",
}

NICHE_ORDER = [
    "Tumour Core", "SyS-CAF Boundary", "SyS: Epithelial Enriched",
    "Tumour with Infiltrating Immune", "Lymphoid-enriched Niche", "CAF and TAM-enriched",
    "Perineural Immune Niche", "Vasculature Niche", "Host Skeletal Muscle",
]
