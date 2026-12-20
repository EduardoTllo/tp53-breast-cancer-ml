"""Gene selection, the 146 configurations, and the repeated and nested cross-validation."""
import os
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, VarianceThreshold
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import get_scorer
from sklearn.model_selection import ParameterGrid, RepeatedStratifiedKFold
from sklearn.naive_bayes import GaussianNB
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.tree import DecisionTreeClassifier
from xgboost import XGBClassifier

from tp53_ml.data import SEED

# False "matmul" warnings of NumPy on macOS. The variable also reaches the parallel workers.
os.environ["PYTHONWARNINGS"] = "ignore"
warnings.filterwarnings("ignore", category=RuntimeWarning)

K = 100  # genes selected in each training fold
CV = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=SEED)
OUTER = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=SEED)
auc = get_scorer("roc_auc")

# algorithm: (estimator, needs scaling, values compared)
GRIDS = {
    "Logistic regression": (LogisticRegression(max_iter=5000, random_state=SEED), True,
                            {"C": [0.001, 0.01, 0.1, 1, 10]}),
    "Linear SVM": (SVC(kernel="linear", random_state=SEED), True, {"C": [0.001, 0.01, 0.1, 1, 10]}),
    "RBF SVM": (SVC(random_state=SEED), True, {"C": [0.1, 1, 10], "gamma": [0.001, "scale"]}),
    "Random forest": (RandomForestClassifier(n_estimators=300, random_state=SEED), False,
                      {"max_depth": [3, 6, None], "min_samples_leaf": [5, 3, 1]}),
    "Decision tree": (DecisionTreeClassifier(random_state=SEED), False,
                      {"max_depth": [2, 4, None], "min_samples_leaf": [8, 4, 2]}),
    "Gaussian naive Bayes": (GaussianNB(), True, {"var_smoothing": [1, 0.1, 0.01, 1e-9]}),
    "XGBoost": (XGBClassifier(random_state=SEED, n_jobs=1), False,
                {"n_estimators": [100, 200, 300], "max_depth": [2, 3, 4], "learning_rate": [0.03, 0.05, 0.10],
                 "subsample": [0.8, 1.0], "colsample_bytree": [0.8, 1.0]}),
}
# One row per configuration: the names in TABLE, the model and its scaling in CONFIGS.
CONFIGS, TABLE = [], []
for name, (model, scale, grid) in GRIDS.items():
    for params in ParameterGrid(grid):
        CONFIGS.append((clone(model).set_params(**params), scale))
        TABLE.append({"model": name, "parameters": ", ".join(f"{k}={params[k]}" for k in grid)})
TABLE = pd.DataFrame(TABLE)


def welch_t(X, y):
    """Welch's t statistic of each gene. Positive: higher expression in TP53 mutated tumors."""
    X, y = np.asarray(X, dtype=float), np.asarray(y)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = stats.ttest_ind(X[y == 1], X[y == 0], equal_var=False).statistic
    return np.nan_to_num(t)  # a gene that is constant in both classes gets 0


def welch_score(X, y):
    return np.abs(welch_t(X, y))


def gene_filter(k=K):
    """The steps before the model. They are fitted only with the training patients of each fold."""
    return Pipeline([("imputer", SimpleImputer(strategy="median")), ("variance", VarianceThreshold()),
                     ("selector", SelectKBest(welch_score, k=k))])


def make_pipeline(model, scale, k=K):
    return Pipeline([*gene_filter(k).steps, ("scaler", StandardScaler() if scale else "passthrough"),
                     ("model", model)])


def fold_scores(X, y, train, valid, k=K):
    """ROC-AUC of the 146 configurations in one fold. Gene selection and scaling are fitted once for all."""
    genes = gene_filter(k).fit(X[train], y[train])
    raw = genes.transform(X[train]), genes.transform(X[valid])
    scaler = StandardScaler().fit(raw[0])
    scaled = scaler.transform(raw[0]), scaler.transform(raw[1])
    return [auc(clone(model).fit((scaled if scale else raw)[0], y[train]), (scaled if scale else raw)[1], y[valid])
            for model, scale in CONFIGS]


def repeated_cv(X, y, k=K):
    """One row per fold (50) and one column per configuration (146)."""
    return np.array(Parallel(n_jobs=-1)(delayed(fold_scores)(X, y, a, b, k) for a, b in CV.split(X, y)))


def highest(scores):
    """Configuration with the highest mean ROC-AUC. In an exact tie, the first of the list."""
    return int(scores.mean(axis=0).round(10).argmax())


def nested_cv(X, y, k=K):
    """In each of the 15 outer folds, select with `repeated_cv` and evaluate in the patients kept aside."""
    rows = []
    for inside, outside in OUTER.split(X, y):
        chosen = highest(repeated_cv(X[inside], y[inside], k))
        fitted = make_pipeline(*CONFIGS[chosen], k).fit(X[inside], y[inside])
        rows.append({**TABLE.loc[chosen], "roc_auc": auc(fitted, X[outside], y[outside])})
    return pd.DataFrame(rows)


def t_interval(values):
    """95% interval of a mean with the t distribution."""
    return stats.t.interval(0.95, len(values) - 1, np.mean(values), stats.sem(values))
