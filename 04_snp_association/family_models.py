"""Shared covariates and family-stratified conditional logistic regression."""

import numpy as np
import pandas as pd
from patsy import dmatrix
from statsmodels.discrete.conditional_models import ConditionalLogit
from statsmodels.formula.api import logit
from statsmodels.tools.sm_exceptions import PerfectSeparationError


BASES = ["A", "C", "T", "G"]
MIN_COMPLETE = 5
L1_ALPHA = 0.1
COVARIATES = ["asd", "sex", "age_at_registration_years", "family_sf_id", "WGS_batch", "WGS_depth"]
PREDICTORS = "MAF + sex + age_at_registration_years + lgRA + WGS_depth + C(WGS_batch)"
LOGIT_FORMULA = "asd ~ " + PREDICTORS


def species_mapping(path):
    table = pd.read_csv(path, sep="\t", dtype=str)
    table.columns = table.columns.str.strip().str.lower()
    if not table.columns.is_unique:
        raise ValueError("Duplicate column names in the species map.")
    mapping = table.set_index("scaffold")["species"]
    if not mapping.index.is_unique or mapping.index.hasnans or mapping.isna().any():
        raise ValueError("Expected one species per scaffold.")
    return mapping


def normalize_id(values):
    ids = values.astype("string").str.strip().str.split(".", regex=False).str[0]
    if ids.isna().any() or ids.eq("").any() or ids.duplicated().any():
        raise ValueError("Missing or duplicate sample ID after normalization.")
    return ids


def read_counts(frame):
    # An absent base count is encoded as zero in the per-site exports.
    counts = frame[BASES].fillna(0).apply(pd.to_numeric)
    if (not np.isfinite(counts).to_numpy().all() or (counts < 0).any().any()
            or not counts.eq(np.floor(counts)).all().all()):
        raise ValueError("Invalid base counts.")
    return counts.astype(np.int64)


def fit_counts(frame, major=None):
    """Define the base in discovery; pass that same base for validation."""
    counts = read_counts(frame)
    if major is None:
        major = counts.sum(axis=0).idxmax()
    if major not in BASES:
        raise ValueError("Unknown discovery major base.")
    depth = counts.sum(axis=1)
    site = frame.drop(columns=BASES)
    site["MAF"] = counts[major] / depth.where(depth.gt(0))
    return {"global_major": major, "n_zero_depth": int(depth.eq(0).sum()), **fit_site(site)}


def prepare_model_df(frame):
    columns = ["spid", "MAF", "lgRA"] + COVARIATES
    missing = sorted(set(columns) - set(frame))
    if missing:
        raise ValueError(f"Missing required columns: {missing}")
    data = frame[columns].copy()
    data["spid"] = normalize_id(data["spid"])
    data["asd"] = data["asd"].astype(str).str.strip().str.upper().map(
        {"TRUE": 1, "FALSE": 0, "1": 1, "0": 0, "1.0": 1, "0.0": 0,
         "ASD": 1, "NON-ASD": 0})
    for col in ("MAF", "age_at_registration_years", "lgRA", "WGS_depth"):
        data[col] = pd.to_numeric(data[col], errors="coerce")
    for col in ("family_sf_id", "sex", "WGS_batch"):
        data[col] = data[col].astype("string").str.strip().replace("", pd.NA)
    # No coverage is not evidence of a measured zero allele frequency.
    if set(BASES).issubset(frame):
        data.loc[read_counts(frame).sum(axis=1).eq(0), "MAF"] = np.nan
    data = data.replace([np.inf, -np.inf], np.nan).dropna().copy()
    for col in ("family_sf_id", "sex", "WGS_batch"):
        data[col] = data[col].astype(str)
    if len(data) < MIN_COMPLETE:
        raise ValueError(f"Fewer than {MIN_COMPLETE} complete observations.")
    if data["asd"].nunique() != 2 or data["MAF"].nunique() < 2:
        raise ValueError("Both ASD status and MAF must vary.")
    if not data["MAF"].between(0, 1).all():
        raise ValueError("MAF outside [0, 1].")
    if data.groupby("family_sf_id").size().max() > 2:
        raise ValueError("More than two participants in a matched family.")
    return data


def conditional_design(frame):
    # Let Patsy choose reference levels before removing the intercept. A full
    # set of batch indicators would reintroduce a constant column combination.
    design = dmatrix(PREDICTORS, frame, return_type="dataframe", NA_action="raise")
    return design.drop(columns="Intercept")


def fit_conditional(frame):
    informative = frame.groupby("family_sf_id")["asd"].transform("nunique").eq(2)
    pairs = frame.loc[informative]
    if pairs.empty:
        raise ValueError("No family has both ASD and non-ASD observations.")
    groups = pairs["family_sf_id"]
    design = conditional_design(pairs)
    # A predictor constant within every family cancels from the likelihood.
    varying = design.groupby(groups).nunique().gt(1).any()
    if not varying["MAF"]:
        raise ValueError("No within-family variation in MAF.")
    model = ConditionalLogit(pairs["asd"], design.loc[:, varying], groups=groups)
    result = model.fit(method="lbfgs", disp=False, maxiter=500, pgtol=1e-5)
    if not np.isfinite([result.params["MAF"], result.pvalues["MAF"]]).all():
        raise ValueError("No finite conditional MAF estimate or P value.")
    return result


def fit_site(frame):
    """Apply exactly the same eligibility, adjustment and fallback in both datasets."""
    data = prepare_model_df(frame)
    error = ""
    try:
        result = fit_conditional(data)
        model_type = "CLR"
        fitted = data.loc[data.groupby("family_sf_id")["asd"].transform("nunique").eq(2)]
    except (ValueError, ArithmeticError, np.linalg.LinAlgError, PerfectSeparationError) as exc:
        # This is unstratified: never describe these rows as conditional results.
        error = f"{type(exc).__name__}: {str(exc)[:150]}"
        fitted = data
        result = logit(LOGIT_FORMULA, data=fitted).fit_regularized(
            method="l1", alpha=L1_ALPHA, disp=0, maxiter=500)
        model_type = "Penalized"
    coef = float(result.params["MAF"])
    pvalue = float(result.pvalues["MAF"])
    return {
        "n": len(data),
        "n_model": len(fitted),
        "n_family": fitted["family_sf_id"].nunique(),
        "n_case": int(fitted["asd"].eq(1).sum()),
        "n_control": int(fitted["asd"].eq(0).sum()),
        "coef": coef,
        "pvalue": pvalue,
        "model_type": model_type,
        "conditional_error": error,
        "lgRA_adjusted": True,
        "maf_mean": fitted["MAF"].mean(),
        "maf_sd": fitted["MAF"].std(ddof=1),
    }
