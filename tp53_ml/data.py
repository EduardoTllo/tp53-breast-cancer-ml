"""Folders, random seed, and the training and test patients of each cohort."""
from pathlib import Path

import pandas as pd
from sklearn.model_selection import train_test_split

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS, FIGURES = ROOT / "data", ROOT / "results", ROOT / "figures"
SEED = 42
COHORTS = {"cptac_gdc_2025": "CPTAC GDC 2025", "smc_2018": "SMC 2018"}


def load(cohort):
    """Expression, log2(TPM + 1), and TP53 status (1 = mutated), as saved by notebook 01."""
    X = pd.read_parquet(DATA / f"{cohort}_expression.parquet")
    y = pd.read_csv(DATA / f"{cohort}_tp53.csv", index_col="sample")["tp53_mutated"]
    return X, y.loc[X.index]


def split(cohort):
    """X_train, X_test, y_train, y_test. Stratified 80/20 split, the same in all the notebooks."""
    X, y = load(cohort)
    return train_test_split(X, y, test_size=0.2, random_state=SEED, stratify=y)
