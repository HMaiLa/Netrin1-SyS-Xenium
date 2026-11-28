"""BANKSY Leiden clustering on the Harmony-corrected BANKSY embedding.

Status: updated — final version used for the manuscript.

Run as a script (not in Jupyter) because of memory use on ~500k cells:

    python scripts/run_banksy_clustering.py --lam 0.2   # cell typing     (after notebook 01 §4)
    python scripts/run_banksy_clustering.py --lam 0.8   # spatial domains (after notebook 03 §3)

Input  : adata_banksy_samples_wHarmony_<date>.h5ad   (written by notebook 01 / 03)
Output : BANKSY_leiden_harmony_samples_nn25[_niche_repeat].pkl  (read by notebook 01 §6 / 03 §5)
"""
import argparse
import sys
from pathlib import Path

import scanpy as sc
from banksy.cluster_methods import run_Leiden_partition

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import (H5AD_BANKSY_HARMONY, H5AD_BANKSY_NICHE_HARMONY,  # noqa: E402
                    PKL_BANKSY_CLUSTERS, PKL_BANKSY_NICHE_CLUSTERS)

RUNS = {
    # lambda: (input h5ad, Leiden resolutions, output pkl)
    0.2: (H5AD_BANKSY_HARMONY, [0.3, 0.5], PKL_BANKSY_CLUSTERS),
    0.8: (H5AD_BANKSY_NICHE_HARMONY, [0.1, 0.3, 0.5], PKL_BANKSY_NICHE_CLUSTERS),
}

NBR_WEIGHT_DECAY = "scaled_gaussian"
NUM_NN = 25            # neighbours for the Leiden graph (reduced from 50 to limit the number of edges)
PARTITION_SEED = 1234
MAX_LABELS = 10


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lam", type=float, required=True, choices=sorted(RUNS),
                        help="BANKSY lambda: 0.2 = cell typing, 0.8 = spatial domains")
    args = parser.parse_args()

    in_h5ad, resolutions, out_pkl = RUNS[args.lam]
    adata = sc.read_h5ad(in_h5ad)

    # wrap in the nested dict expected by the BANKSY utilities
    banksy_dict_concat = {NBR_WEIGHT_DECAY: {args.lam: {"adata": adata}}}

    banksy_df, max_num_labels = run_Leiden_partition(
        banksy_dict_concat,
        resolutions,
        num_nn=NUM_NN,
        num_iterations=-1,
        partition_seed=PARTITION_SEED,
        match_labels=True,
        max_labels=MAX_LABELS,
    )
    banksy_df.to_pickle(out_pkl)
    print(f"Done (lambda = {args.lam}). max_num_labels = {max_num_labels}. Saved {out_pkl}")


if __name__ == "__main__":
    main()
