# Prediction of TP53 mutation status from breast cancer gene expression

This repository has the code of the manuscript "Machine Learning Prediction of TP53 Mutation Status from Breast
Cancer Gene Expression Datasets" (Eduardo Tello and Raji Sundararajan). The code predicts if a breast tumor has a
TP53 mutation from its RNA-seq expression, in 2 public cohorts of cBioPortal. Each cohort is analyzed separately.

| | CPTAC GDC 2025 | SMC 2018 |
| --- | --- | --- |
| Patients (TP53 mutated) | 105 (41) | 167 (81) |
| Training / test patients | 84 / 21 | 133 / 34 |
| Selected model | RBF SVM | XGBoost |
| ROC-AUC, repeated cross-validation | 0.875 | 0.837 |
| ROC-AUC, nested cross-validation (95% CI) | 0.843 (0.798-0.889) | 0.829 (0.794-0.864) |
| ROC-AUC, test patients (95% CI) | 0.817 (0.615-0.971) | 0.882 (0.736-1.000) |

![Study methods](figures/Figure1.png)

## Structure

```text
notebooks/     the analysis, in the order in which it is run
tp53_ml/       code shared by the notebooks
  data.py        folders, random seed, and training and test patients
  models.py      gene selection, the 146 configurations, and the cross-validation
  plots.py       style and export of the figures
data/          gene symbols; notebook 01 downloads the 2 cohorts here (not included)
results/       tables written by the notebooks
figures/       figures of the manuscript
```

| Notebook | What it does | In the manuscript | Time |
| --- | --- | --- | --- |
| `01_data_preparation` | Downloads the cohorts, and builds the expression matrix and the TP53 labels | Tables 1 and 2 | 1 min |
| `02_model_selection` | Repeated and nested cross-validation, and evaluation in the test patients | Tables 3, 4 and 7 | 15 min |
| `03_number_of_genes` | Cross-validation with 25 to 1000 genes, and stability of the selected genes | Tables 6 and 9, Supplementary Table S1 | 2 h 40 min |
| `04_subtype_comparison` | Comparison with the breast cancer subtype in SMC 2018 | Table 5 | 1 min |
| `05_protein_networks` | STRING networks and enriched terms | Table 8 | 4 min |
| `06_figures` | Draws the figures | Figures 2 to 9 | 1 min |

Figure 1 is a diagram, so it is included only as an image. Figure 10 is a map of KEGG with the genes of Table 8
marked by hand. It is not included because the map belongs to KEGG.

## How to run it

Python 3.12 is needed. From the folder of the repository:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -e .
```

On macOS, XGBoost also needs OpenMP (`brew install libomp`).

After that, run the notebooks from 01 to 06. To run all of them from the terminal:

```bash
jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 notebooks/*.ipynb
```

The notebooks are saved with their outputs, so the results can be read without running them. The times are from a
laptop with 10 cores. Notebooks 01 and 05 need an internet connection.

## Reproducibility

- The random seed is 42 in all the steps, and the versions of the packages are fixed in `pyproject.toml`.
- Imputation, gene selection and scaling are fitted again with only the training patients of each fold. The test
  patients are not used to select the genes, the model or the threshold.
- The results of the manuscript were obtained on macOS (Apple silicon). In other systems, the last decimals of the
  tree models can change.
- Notebook 05 uses STRING version 12.0.

## Limits

The cohorts are small, and no model was tested in a cohort different from the one used to train it. For this reason,
these models are for research and not for clinical use.

## Data

- [Breast Cancer (CPTAC GDC, 2025)](https://www.cbioportal.org/study/summary?id=breast_cptac_gdc)
- [Breast Cancer (SMC 2018)](https://www.cbioportal.org/study/summary?id=brca_smc_2018), Kan et al., Nature
  Communications 2018, [doi:10.1038/s41467-018-04129-4](https://doi.org/10.1038/s41467-018-04129-4)
- `data/gene_id_mapping.csv`: the 19,645 protein-coding genes of the cBioPortal gene list
  ([api/genes](https://www.cbioportal.org/api/genes)), with their Entrez identifier and symbol

## Contact

Corresponding author: Raji Sundararajan, rsundara@purdue.edu
