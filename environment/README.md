# Software environments

The analysis used two Jupyter kernels on a Linux VM (x86-64, CUDA-enabled PyTorch).

| File | Kernel | Notebooks |
|---|---|---|
| `xenium.prime_environment.yml` | `xenium.prime` | 01, 02, 03, 06 |
| `xenium.prime_requirements.txt` | `xenium.prime` | 01, 02, 03, 06 |
| `cellcharter-env_requirements.txt` | `cellcharter-env` | 04, 05, 07, 08 |

Key versions in `xenium.prime`: Python 3.12.13, scanpy 1.11.5, squidpy 1.8.1, anndata 0.12.10, numpy 1.26.4,
pandas 2.3.3, harmonypy 0.2.0, umap-learn 0.5.11, leidenalg 0.11.0.
Key versions in `cellcharter-env`: Python 3.12, cellcharter 0.3.7, scvi-tools 1.5.0.post1, lightning 2.4.0, torch 2.4.1,
scanpy 1.12.2, squidpy 1.8.3, anndata 0.13.2, numpy 2.4.6, pandas 2.3.3, scipy 1.18.0, statsmodels 0.14.6.
About 110 packages in this environment were installed with conda, so `pip freeze` recorded a build path instead of a
version. They are listed without a version at the end of the file.

BANKSY (`pybanksy`) was installed from GitHub at commit
[`43e2d69`](https://github.com/prabhakarlab/Banksy_py/tree/43e2d692db6705c0195039764194473912e4cfc2).

## Recreate an environment

With conda:

```bash
conda env create -f environment/xenium.prime_environment.yml
conda activate xenium.prime
python -m ipykernel install --user --name xenium.prime
```

Or with pip in a fresh Python 3.12 environment:

```bash
pip install -r environment/xenium.prime_requirements.txt
```

The pinned `nvidia-*`, `torch` and `triton` packages are Linux/CUDA builds. On other platforms, remove those lines and let
pip resolve a CPU build of PyTorch. None of the notebooks need a GPU.
