#!/usr/bin/env python3
"""Validation of lead SNPs with lgRA adjustment and discovery-coded MAF.

Revised analysis, not the historical unadjusted-for-abundance script.
"""

import argparse
from functools import partial
import multiprocessing as mp
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from family_models import BASES, fit_counts


def log_failure(snp_file, reason, detail=""):
    print(f"{snp_file.name}\t{reason}\t{detail}", file=sys.stderr, flush=True)


def parse_snp_id(filename):
    base = os.path.basename(filename)
    if base.endswith(".txt"):
        base = base[:-4]
    if "-" in base:
        scaffold, position = base.rsplit("-", 1)
    else:
        scaffold, position = base, ""
    return scaffold, position, base


def load_alleles(path):
    if path.suffix.lower() == ".xlsx":
        table = pd.read_excel(path, sheet_name="S4_SNP_MWAS", header=4,
                              usecols=["SNP", "Major_allele", "Independent_lead_SNP"])
        table = table.loc[table.Independent_lead_SNP.eq(True)]
    else:
        table = pd.read_csv(path, sep="\t", dtype=str)
    table = table.rename(columns={"SNP": "snp", "Major_allele": "global_major"})
    alleles = table.set_index("snp")["global_major"].str.strip().str.upper()
    if alleles.empty or not alleles.index.is_unique or alleles.index.hasnans or not alleles.isin(BASES).all():
        raise ValueError("Expected a unique discovery major base per SNP.")
    return alleles.to_dict()


def process_snp(snp_file, alleles):
    try:
        scaffold, position, snp_id = parse_snp_id(snp_file)
        frame = pd.read_csv(snp_file, sep="\t", dtype={"spid": str, "family_sf_id": str})
        fit = fit_counts(frame, major=alleles[snp_id])
        return {"snp": snp_id, "scaffold": scaffold, "position": position,
                **fit, "OR": float(np.exp(fit["coef"]))}
    except Exception as exc:
        log_failure(snp_file, type(exc).__name__, str(exc)[:200])
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snp-dir", type=Path, required=True, help="Directory of lead SNP files")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--alleles", type=Path, required=True,
                        help="Discovery leads TSV (snp, global_major) or S4 workbook")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    files = sorted(args.snp_dir.glob("*.txt"))
    if not files:
        parser.error("No validation SNP files found.")
    alleles = load_alleles(args.alleles)
    if {f.stem for f in files} != set(alleles):
        parser.error("The validation files and discovery lead SNP IDs must match exactly.")
    run = partial(process_snp, alleles=alleles)
    with mp.Pool(args.workers) as pool:
        results = [row for row in pool.imap(run, files, chunksize=10) if row is not None]
    if not results:
        raise SystemExit("No SNP returned an estimate; see stderr.")
    out = pd.DataFrame(results).sort_values("pvalue", na_position="last")
    out["p_fdr_bh"] = np.nan
    valid_p = out["pvalue"].notna()
    if valid_p.any():
        p = out.loc[valid_p, "pvalue"].to_numpy()
        order = np.argsort(p)
        ranked = p[order]
        m = len(ranked)
        q = ranked * m / np.arange(1, m + 1)
        q = np.minimum.accumulate(q[::-1])[::-1]
        q = np.clip(q, 0, 1)
        fdr = np.empty(m)
        fdr[order] = q
        out.loc[valid_p, "p_fdr_bh"] = fdr
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output_dir / "validation_with_lgRA.tsv", sep="\t", index=False)
    print(f"Files: {len(files)}, returned: {len(out)}, models: {out.model_type.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
