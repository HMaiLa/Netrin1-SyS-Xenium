"""Helper functions shared by the analysis notebooks.

These are the functions that were repeated across the original notebooks,
collected in one place. The logic is unchanged from the versions used for the
manuscript.
"""
import os
import re
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse, stats
from scipy.stats import median_abs_deviation


# ---------------------------------------------------------------------------
# Loading and QC
# ---------------------------------------------------------------------------
def load_xenium_samples(raw_dir):
    """Read every `lameX-Y` Xenium output folder in `raw_dir`.

    Returns a dict {sample_name: AnnData} with cells.csv as .obs, centroids in
    .obsm["spatial"], and obs_names prefixed with the sample name.
    """
    adatas = {}
    for sample_folder in os.listdir(raw_dir):
        sample_path = os.path.join(raw_dir, sample_folder)
        if not os.path.isdir(sample_path):
            continue
        match = re.search(r"lame\d+-\d+", sample_folder)
        if not match:
            continue
        sample_name = match.group()
        h5_path = os.path.join(sample_path, "cell_feature_matrix.h5")
        cells_path = os.path.join(sample_path, "cells.csv")
        if not (os.path.exists(h5_path) and os.path.exists(cells_path)):
            continue
        adata = sc.read_10x_h5(h5_path)
        df = pd.read_csv(cells_path)
        df.set_index(adata.obs_names, inplace=True)
        adata.obs = df.copy()
        adata.obsm["spatial"] = adata.obs[["x_centroid", "y_centroid"]].to_numpy()
        adatas[sample_name] = adata

    for sample, adata in adatas.items():
        adata.obs["original_cell_id"] = adata.obs_names.copy()  # keep original barcode
        adata.obs["sample"] = sample
        adata.obs_names = [f"{sample}_{cid}" for cid in adata.obs_names]
        adata.uns["sample"] = sample
    return adatas


def mad_outlier(adata, metric, n_mads=5):
    """True for cells more than `n_mads` MADs from the median of `metric`."""
    M = adata.obs[metric]
    return (M < np.median(M) - n_mads * median_abs_deviation(M)) | \
           (M > np.median(M) + n_mads * median_abs_deviation(M))


def mad_bounds(adata, metric, n_mads):
    M = adata.obs[metric]
    mad = median_abs_deviation(M)
    med = np.median(M)
    return med - n_mads * mad, med + n_mads * mad


def add_log_qc(adata):
    sc.pp.calculate_qc_metrics(adata, inplace=True, percent_top=None)
    adata.obs["log1p_total_counts"] = np.log1p(adata.obs["total_counts"])
    adata.obs["log1p_n_genes_by_counts"] = np.log1p(adata.obs["n_genes_by_counts"])
    return adata


def qc_filter_normalise(merged, n_mads=5, min_cells=5):
    """Per-sample MAD filtering + library-size normalisation + log1p.

    Cells are removed if log1p total counts OR log1p genes detected is more than
    `n_mads` MADs from the sample median (n_mads = 5 chosen in notebook 01).
    Genes detected in fewer than `min_cells` cells of that sample are removed.
    Raw counts are kept in .layers["counts"], log-normalised in .layers["lognorm"].

    Returns a list of per-sample AnnData objects (gene sets can differ per sample).
    """
    samples = [merged[merged.obs["sample"] == s].copy() for s in merged.obs["sample"].unique()]
    for i, adata in enumerate(samples):
        adata = add_log_qc(adata.copy())
        adata.obs["outlier"] = (
            mad_outlier(adata, "log1p_total_counts", n_mads=n_mads) |
            mad_outlier(adata, "log1p_n_genes_by_counts", n_mads=n_mads)
        )
        adata = adata[~adata.obs["outlier"]].copy()
        sc.pp.filter_genes(adata, min_cells=min_cells)

        adata.layers["counts"] = adata.X.copy()
        sc.pp.normalize_total(adata, inplace=True)
        sc.pp.log1p(adata)
        adata.layers["lognorm"] = adata.X.copy()
        samples[i] = adata

    for i, adata in enumerate(samples):
        print(f"Sample {i+1} ({adata.obs['sample'].iloc[0]}): {adata.n_obs} cells, {adata.n_vars} genes")
    return samples


def load_and_qc(raw_dir, n_mads=5, min_cells=5):
    """Load all sections, merge, then apply `qc_filter_normalise`.

    Returns (merged, samples): the merged raw object and the per-sample filtered list.
    """
    adatas = load_xenium_samples(raw_dir)
    for sample, adata in adatas.items():
        print(sample, adata.shape[1], "genes")  # check that it's safe to merge
    merged = ad.concat(adatas, merge="same")
    merged.obs["sample"] = merged.obs["sample"].astype(str)
    samples = qc_filter_normalise(merged, n_mads=n_mads, min_cells=min_cells)
    return merged, samples


# ---------------------------------------------------------------------------
# BANKSY
# ---------------------------------------------------------------------------
def run_banksy_per_sample(samples, out_dir, k_geom, nbr_weight_decay, max_m, lambda_list):
    """Build the BANKSY matrix for each sample separately and write it to `out_dir`."""
    from banksy.embed_banksy import generate_banksy_matrix
    from banksy.initialize_banksy import initialize_banksy
    import gc

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for i, adata in enumerate(samples, start=1):
        sample_id = str(adata.obs["sample"].iloc[0]) if "sample" in adata.obs else f"Sample{i}"
        print(f"Running BANKSY on sample {sample_id}: n={adata.n_obs}")
        adata_run = adata.copy()

        banksy_dict = initialize_banksy(
            adata=adata_run,
            coord_keys=(None, None, "spatial"),
            num_neighbours=k_geom,
            nbr_weight_decay=nbr_weight_decay,
            max_m=max_m,
            plt_edge_hist=False,
            plt_nbr_weights=False,
            plt_agf_angles=False,
            plt_theta=False,
        )
        banksy_dict, banksy_matrix = generate_banksy_matrix(
            adata_run, banksy_dict, lambda_list=lambda_list, max_m=max_m
        )
        lam = lambda_list[0]
        adata_banksy = banksy_dict[nbr_weight_decay][lam]["adata"].copy()
        adata_banksy.obs["sample"] = sample_id
        adata_banksy.obs["sample_key"] = sample_id

        path = out_dir / f"banksy_{sample_id}.h5ad"
        adata_banksy.write_h5ad(path)  # save immediately to keep memory low
        written.append(path)
        del adata_run, banksy_dict, banksy_matrix, adata_banksy
        gc.collect()
        print(f"Finished {sample_id}, saved to {path}\n")
    return written


def concat_banksy_matrices(in_dir, exclude_samples):
    """Reload per-sample BANKSY matrices (minus `exclude_samples`), restrict to the
    features shared by all samples, and concatenate.

    Note: one section keeps fewer genes after per-sample filtering, so the
    shared feature set is smaller than the panel.
    """
    all_files = sorted(Path(in_dir).glob("*.h5ad"))
    keep_files = [f for f in all_files if not any(o in f.name for o in exclude_samples)]
    print("Keeping:", [f.name for f in keep_files])
    adatas = [sc.read_h5ad(p) for p in keep_files]

    common_features = set(adatas[0].var_names)
    for a in adatas[1:]:
        common_features &= set(a.var_names)
    common_features = sorted(common_features)
    print(f"Shared BANKSY features: {len(common_features)} / {[a.n_vars for a in adatas]}")
    adatas = [a[:, common_features].copy() for a in adatas]
    for a in adatas:
        assert list(a.var_names) == common_features, "Feature order mismatch!"

    for a in adatas:  # sparse float32 to keep memory manageable
        if not sparse.issparse(a.X):
            a.X = sparse.csr_matrix(a.X)
        a.X = a.X.astype(np.float32)
        for layer_name in a.layers:
            if not sparse.issparse(a.layers[layer_name]):
                a.layers[layer_name] = sparse.csr_matrix(a.layers[layer_name])
            a.layers[layer_name] = a.layers[layer_name].astype(np.float32)

    for a in adatas:  # unique cell IDs: "<sample>_<cell_id>_<sample>"
        sample = a.obs["sample"].iloc[0]
        a.obs_names = [f"{cell}_{sample}" for cell in a.obs_names]

    concat = ad.concat(
        adatas, label="sample_batch", join="outer",
        keys=[a.obs["sample"].iloc[0] for a in adatas], index_unique=None,
    )

    # sanity checks
    assert concat.n_obs == sum(a.n_obs for a in adatas)
    assert concat.obs_names.is_unique, "Duplicate obs_names after concat"
    assert concat.n_vars == len(common_features)
    X = concat.X
    nan_count = np.isnan(X.toarray()).sum() if hasattr(X, "toarray") else np.isnan(X).sum()
    assert nan_count == 0, "Unexpected NaNs after concat!"
    print(f"Concatenated: {concat.n_obs} cells x {concat.n_vars} features")
    print(concat.obs["sample"].value_counts())
    return concat


def run_harmony_umap(ad_b, pc_key="reduced_pc_20", batch_key="sample", umap_seed=42):
    """Harmony on the BANKSY PCs, UMAP on the corrected PCs, then overwrite the
    default PCA/UMAP slots with the Harmony-corrected versions."""
    import harmonypy as hm
    import umap

    ho = hm.run_harmony(ad_b.obsm[pc_key], ad_b.obs[[batch_key]].copy(), vars_use=[batch_key])
    Z = ho.Z_corr  # recent harmonypy already returns (n_cells, n_pcs); no transpose needed
    ad_b.obsm[f"{pc_key}_harmony"] = np.asarray(Z, dtype=np.float32)

    reducer = umap.UMAP(random_state=umap_seed)
    ad_b.obsm[f"{pc_key}_harmony_umap"] = reducer.fit_transform(ad_b.obsm[f"{pc_key}_harmony"])

    ad_b.obsm[pc_key] = ad_b.obsm[f"{pc_key}_harmony"]
    ad_b.obsm[f"{pc_key}_umap"] = ad_b.obsm[f"{pc_key}_harmony_umap"]
    return ad_b


def transfer_banksy_labels(adata_expr, banksy_df, res_map, copy_embeddings=False):
    """Copy BANKSY cluster labels (and optionally PCA/UMAP) onto `adata_expr`.

    BANKSY labels are positional, so they are first attached to the BANKSY
    AnnData in its own order, and only then re-indexed to `adata_expr`.
    `res_map` = {new obs column: banksy_df row name}.
    """
    first_key = next(iter(res_map.values()))
    adata_banksy = banksy_df.loc[first_key, "adata"].copy()
    # "<sample>_<cell>_<sample>" -> "<sample>_<cell>" to match adata_expr
    adata_banksy.obs_names = adata_banksy.obs_names.str.replace(r"_[^_]+$", "", regex=True)

    expr_ids, banksy_ids = set(adata_expr.obs_names), set(adata_banksy.obs_names)
    print("expr n:", len(expr_ids), "| banksy n:", len(banksy_ids),
          "| shared:", len(expr_ids & banksy_ids))

    for col, key in res_map.items():
        adata_banksy.obs[col] = pd.Categorical(banksy_df.loc[key, "labels"].dense)
    if copy_embeddings:
        adata_banksy.obsm["X_pca"] = adata_banksy.obsm["reduced_pc_20"]
        adata_banksy.obsm["X_umap"] = adata_banksy.obsm["reduced_pc_20_umap"]

    aligned = adata_banksy[adata_expr.obs_names].copy()
    assert np.array_equal(aligned.obs_names, adata_expr.obs_names)

    for col in res_map:
        adata_expr.obs[col] = aligned.obs[col].values
        assert adata_expr.obs[col].isna().sum() == 0, f"{col} has NaNs after transfer!"
    if copy_embeddings:
        for k in ["X_pca", "X_umap"]:
            adata_expr.obsm[k] = aligned.obsm[k]
            assert adata_expr.obsm[k].shape[0] == adata_expr.n_obs
    return adata_expr, adata_banksy


# ---------------------------------------------------------------------------
# Annotation
# ---------------------------------------------------------------------------
def any_marker_positive(adata, genes, cluster_mask, layer="counts", min_count=3):
    """True for cells in `cluster_mask` with >= `min_count` raw counts of ANY gene in `genes`."""
    expr = adata[:, genes].layers[layer] if layer else adata[:, genes].X
    expr = np.asarray(expr.todense()) if hasattr(expr, "todense") else np.asarray(expr)
    positive = (expr >= min_count).any(axis=1)
    return positive & cluster_mask


def top_markers_table(adata, groupby, n_genes=30, numeric_clusters=False):
    """Wilcoxon markers per group, top `n_genes` per group, as one long table."""
    sc.tl.rank_genes_groups(adata, groupby, method="wilcoxon")
    col = adata.obs[groupby]
    groups = col.cat.categories.tolist() if hasattr(col, "cat") else col.unique().tolist()
    frames = []
    for group in map(str, groups):
        df = sc.get.rank_genes_groups_df(adata, group=group).head(n_genes)
        df["cluster"] = group
        frames.append(df)
    markers = pd.concat(frames, ignore_index=True)
    markers = markers[["cluster", "names", "scores", "logfoldchanges", "pvals", "pvals_adj"]]
    if numeric_clusters:
        markers["cluster"] = markers["cluster"].astype(int)
    return markers.sort_values(["cluster", "scores"], ascending=[True, False])


def plot_composition(obs, sample_col, label_col, colors=None, colormap="tab20",
                     save=None, figsize=(10, 6), legend_title=None):
    """Stacked bar plot of label proportions per sample."""
    comp = pd.crosstab(obs[sample_col], obs[label_col], normalize="index")
    fig, ax = plt.subplots(figsize=figsize)
    if colors is not None:
        comp.plot(kind="bar", stacked=True, ax=ax, width=0.8, color=[colors[c] for c in comp.columns])
    else:
        comp.plot(kind="bar", stacked=True, ax=ax, width=0.8, colormap=colormap)
    ax.set_ylabel("Proportion of cells")
    ax.set_xlabel("Sample")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", title=legend_title or label_col)
    ax.grid(False)
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    if save:
        plt.savefig(save, dpi=300, bbox_inches="tight")
    plt.show()
    return comp


# ---------------------------------------------------------------------------
# Statistics (sample-level; n = 3 vs 3)
# ---------------------------------------------------------------------------
def pooled_effect_size(g1, g2):
    """Cohen's d with pooled SD (g1 - g2)."""
    n1, n2 = len(g1), len(g2)
    pooled_sd = np.sqrt(((n1 - 1) * g1.var(ddof=1) + (n2 - 1) * g2.var(ddof=1)) / (n1 + n2 - 2))
    return (g1.mean() - g2.mean()) / pooled_sd if pooled_sd > 0 else np.nan


def ttest_ctrl_vs_np137(df, value_col, group_col="group"):
    """Student's t-test (equal variance), CTRL vs NP137."""
    g1 = df.loc[df[group_col] == "CTRL", value_col]
    g2 = df.loc[df[group_col] == "NP137", value_col]
    t, p = stats.ttest_ind(g1, g2, equal_var=True)
    return dict(n_CTRL=len(g1), n_NP137=len(g2), CTRL_mean=g1.mean(), NP137_mean=g2.mean(),
                CTRL_sd=g1.std(ddof=1), NP137_sd=g2.std(ddof=1),
                t_stat=t, p_value=p, effect_size=pooled_effect_size(g1, g2))


# ---------------------------------------------------------------------------
# Neighbourhood enrichment (squidpy), per sample
# ---------------------------------------------------------------------------
def nhood_zscores_per_sample(adata, cluster_key, sample_key="sample_ID", radius=50, seed=112233):
    """squidpy neighbourhood-enrichment z-scores, computed separately for each sample
    (radius-based graph, `radius` in µm). Returns {sample: z-score DataFrame}."""
    import squidpy as sq

    zscores = {}
    for sample in adata.obs[sample_key].unique():
        ad_sub = adata[adata.obs[sample_key] == sample].copy()
        sq.gr.spatial_neighbors(ad_sub, coord_type="generic", spatial_key="spatial", radius=radius)
        sq.gr.nhood_enrichment(ad_sub, cluster_key=cluster_key, seed=seed)
        cats = ad_sub.obs[cluster_key].cat.categories
        zscores[sample] = pd.DataFrame(
            ad_sub.uns[f"{cluster_key}_nhood_enrichment"]["zscore"], index=cats, columns=cats
        )
    return zscores


def minmax_nhood_table(zscore_dict, target_cluster, adata, sample_key="sample_ID", group_key="group"):
    """For one target cell type, take its z-score row in every sample (self excluded),
    min-max normalise it within the sample, and return a long table."""
    records = []
    for sample, mat in zscore_dict.items():
        group = adata.obs.loc[adata.obs[sample_key] == sample, group_key].iloc[0]
        row = mat.loc[target_cluster].drop(target_cluster)
        row_norm = (row - row.min()) / (row.max() - row.min())
        for other, raw_z, norm_z in zip(row.index, row.values, row_norm.values):
            records.append(dict(sample_ID=sample, group=group, target_cluster=target_cluster,
                                other_cluster=other, zscore_raw=raw_z, zscore_norm=norm_z))
    return pd.DataFrame(records)


def nhood_stats(df):
    """Per neighbouring cell type: Student's t-test CTRL vs NP137 on min-max
    normalised z-scores (no multiple-testing correction), plus mean difference."""
    results = []
    for other, sub in df.groupby("other_cluster"):
        g1 = sub.loc[sub.group == "CTRL", "zscore_norm"]
        g2 = sub.loc[sub.group == "NP137", "zscore_norm"]
        if len(g1) > 1 and len(g2) > 1:
            t, p = stats.ttest_ind(g1, g2, equal_var=True)
            results.append(dict(other_cluster=other, t=t, p=p, cohens_d=pooled_effect_size(g1, g2),
                                mean_CTRL=g1.mean(), mean_NP137=g2.mean()))
    out = pd.DataFrame(results)
    out["diff"] = out["mean_NP137"] - out["mean_CTRL"]
    return out.sort_values("diff")


def plot_nhood_enrichment(df, stats_df, title, save_path, group_colors,
                          figsize=(25, 7), sort_by="diff"):
    """Box + strip plot of min-max normalised z-scores per neighbouring cell type,
    annotated with per-cell-type p-values."""
    stats_df = stats_df.copy().sort_values(sort_by)
    order = stats_df["other_cluster"]
    assert set(order) == set(df["other_cluster"].unique()), "df and stats_df do not match"

    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(data=df, x="other_cluster", y="zscore_norm", hue="group", palette=group_colors,
                order=order, ax=ax, showfliers=False, boxprops=dict(alpha=0.5), linewidth=1)
    sns.stripplot(data=df, x="other_cluster", y="zscore_norm", hue="group", palette=group_colors,
                  order=order, dodge=True, size=8, ax=ax, edgecolor="black", linewidth=0.5)
    handles, labels = ax.get_legend_handles_labels()
    n_groups = df["group"].nunique()
    ax.legend(handles[:n_groups], labels[:n_groups], title="group", bbox_to_anchor=(1.01, 1), loc="upper left")

    p_lookup = stats_df.set_index("other_cluster")["p"].to_dict()
    y_max = df["zscore_norm"].max()
    for i, cluster in enumerate(order):
        p = p_lookup.get(cluster, np.nan)
        if not np.isnan(p):
            ax.text(i, y_max + 0.05, "p<0.001" if p < 0.001 else f"p={p:.3f}",
                    ha="center", va="bottom", fontsize=9)
    ax.set_ylim(top=y_max + 0.15)
    plt.xticks(rotation=45, ha="right")
    ax.set_title(title)
    ax.set_xlabel(ax.get_xlabel(), fontsize=16)
    ax.set_ylabel(ax.get_ylabel(), fontsize=16)
    ax.tick_params(axis="both", labelsize=12)
    plt.savefig(save_path, bbox_inches="tight")
    plt.tight_layout()
    plt.show()
    return fig, ax, stats_df


# ---------------------------------------------------------------------------
# Ripley's L for a single cell type, per sample
# ---------------------------------------------------------------------------
def ripley_l_single_type(adata, cell_type, label_key="anno_broad_SyS", sample_key="sample_ID",
                         group_key="group", max_cells=8000, max_dist=50, n_simulations=100, seed=None):
    """Ripley's L for cells of one type in each sample (subsampled to `max_cells`
    to keep memory manageable). Returns a long table with L(r) - r."""
    import squidpy as sq

    condition_map = adata.obs.drop_duplicates(sample_key).set_index(sample_key)[group_key]
    records = []
    for sample in adata.obs[sample_key].unique():
        sub = adata[(adata.obs[sample_key] == sample) & (adata.obs[label_key] == cell_type)].copy()
        sub.obs[label_key] = sub.obs[label_key].cat.remove_unused_categories()
        if sub.n_obs > max_cells:
            sc.pp.subsample(sub, n_obs=max_cells, random_state=0)
        kw = dict(seed=seed) if seed is not None else {}
        sq.gr.ripley(sub, cluster_key=label_key, mode="L", n_simulations=n_simulations,
                     max_dist=max_dist, **kw)
        obs = sub.uns[f"{label_key}_ripley_L"]["L_stat"].copy()
        obs["L_minus_r"] = obs["stats"] - obs["bins"]
        obs["sample_ID"], obs["group"] = sample, condition_map[sample]
        records.append(obs)
    return pd.concat(records, ignore_index=True)


def plot_nhood_shift(stats_df, title, save_path, figsize=(6, 8)):
    """Horizontal bars of diff = mean(NP137) - mean(CTRL) of the min-max normalised
    neighbourhood-enrichment z-scores (blue = lower in NP137, red = higher)."""
    st = stats_df.sort_values("diff")
    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(data=st, y="other_cluster", x="diff", ax=ax,
                palette=["#4477AA" if v < 0 else "#CC6677" for v in st["diff"]])
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Δ min-max normalized enrichment (NP137 − CTRL)")
    ax.set_ylabel("")
    ax.set_title(title)
    plt.tight_layout()
    plt.savefig(save_path, bbox_inches="tight")
    plt.show()
    return fig, ax
