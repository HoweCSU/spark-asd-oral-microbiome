#!/usr/bin/env python3
"""Greedy within-species clumping of significant discovery SNPs by absolute Spearman rho."""

import argparse
from collections import defaultdict
from functools import partial
import multiprocessing as mp
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from family_models import species_mapping

RHO_THRESHOLD = 0.3


def select_leads(maf_series_dict):
    """The input preserves ascending P value and original input order on ties."""
    df_maf = pd.DataFrame(maf_series_dict)

    active_snps = list(df_maf.columns)
    selected_snps = []

    while active_snps:
        ref_snp = active_snps.pop(0)
        selected_snps.append(ref_snp)

        if not active_snps:
            break

        # Align on shared sample IDs for each pair, as in the original script.
        corrs = df_maf[active_snps].corrwith(df_maf[ref_snp], method='spearman', drop=True)

        # Undefined correlations did not eliminate either site in the original analysis.
        corrs = corrs.fillna(0.0)

        # Find SNPs highly linked with the lead SNP (|rho| >= RHO_THRESHOLD)
        to_drop = set(corrs[corrs.abs() >= RHO_THRESHOLD].index)

        active_snps = [s for s in active_snps if s not in to_drop]
    return selected_snps


def process_species(item, snp_dir):
    species, rows = item
    maf_series_dict = {}
    pval_map = dict(rows)
    for snp in sorted(pval_map, key=pval_map.get):
        scaffold = snp.rsplit("-", 1)[0]
        path = snp_dir / scaffold / f"{snp}.txt"
        df = pd.read_csv(path, sep="\t", usecols=["spid", "MAF"],
                         dtype={"spid": str, "MAF": np.float32}).dropna(subset=["MAF"])
        if len(df) < 5:
            print(f"Skipping {snp}: fewer than five observed MAF values", file=sys.stderr)
            continue
        if not df.MAF.between(0, 1).all():
            raise ValueError(f"MAF outside [0, 1]: {snp}")
        if df.spid.isna().any() or df.spid.duplicated().any():
            raise ValueError(f"Expected a unique identifier per sample: {snp}")
        maf_series_dict[snp] = df.set_index("spid")["MAF"]
    return [(s, s.rsplit("-", 1)[0], species, pval_map[s]) for s in select_leads(maf_series_dict)]


def load_candidates(args):
    if args.pvalues:
        sites = pd.read_csv(args.pvalues, sep="\t", float_precision="round_trip")
    else:
        paths = sorted(args.discovery_dir.glob("results_*.tsv"))
        if not paths:
            raise ValueError("No results_*.tsv files under --discovery-dir")
        chunks = []
        for path in paths:
            for chunk in pd.read_csv(path, sep="\t", chunksize=100000,
                                     float_precision="round_trip", usecols=["scaffold", "position", "pvalue", "global_major"]):
                hit = chunk.loc[chunk.pvalue < 0.05 / args.test_count].copy()
                if not hit.empty:
                    hit["snp"] = hit.scaffold.astype(str) + "-" + hit.position.astype(str)
                    chunks.append(hit[["snp", "pvalue", "global_major"]])
        if not chunks:
            raise ValueError("No SNPs passed the discovery threshold.")
        sites = pd.concat(chunks).rename(columns={"pvalue": "p_value"})
    if sites.empty or sites.snp.duplicated().any() or not sites.p_value.between(0, 1).all():
        raise ValueError("Expected unique SNPs with P values in [0, 1].")
    mapping = species_mapping(args.species_map)
    grouped = defaultdict(list)
    for snp, pval in sites[["snp", "p_value"]].itertuples(index=False, name=None):
        scaffold = snp.rsplit("-", 1)[0]
        if pd.isna(mapping.get(scaffold)):
            raise ValueError(f"No species for scaffold {scaffold}")
        grouped[mapping[scaffold]].append((snp, pval))
    alleles = sites.set_index("snp")["global_major"] if "global_major" in sites else None
    return grouped, alleles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pvalues", type=Path, help="Prefiltered TSV with snp and p_value")
    source.add_argument("--discovery-dir", type=Path, help="Directory of raw discovery results_*.tsv")
    parser.add_argument("--test-count", type=int, default=9416462, help="Bonferroni denominator for raw results")
    parser.add_argument("--species-map", type=Path, required=True)
    parser.add_argument("--snp-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.test_count < 1:
        parser.error("--test-count must be positive")
    grouped, alleles = load_candidates(args)
    run = partial(process_species, snp_dir=args.snp_dir)
    with mp.Pool(args.workers) as pool:
        results = [row for rows in pool.imap(run, grouped.items()) for row in rows]
    if not results:
        raise SystemExit("No eligible SNPs for clumping.")
    leads = pd.DataFrame(results, columns=["snp", "scaffold", "species", "p_value"])
    if alleles is not None:
        leads["global_major"] = leads["snp"].map(alleles)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    leads.sort_values("p_value", kind="stable").to_csv(args.output, sep="\t", index=False)
    print(f"Lead SNPs: {len(leads)}")


if __name__ == "__main__":
    main()
