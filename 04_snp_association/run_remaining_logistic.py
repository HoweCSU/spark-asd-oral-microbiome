#!/usr/bin/env python3
"""Fit discovery models on one scaffold with reference-coded batch effects."""

import argparse
import multiprocessing as mp
import os
from pathlib import Path
import sys

import pandas as pd
from family_models import COVARIATES, fit_counts, normalize_id, species_mapping


def init_worker(scaffold, mapping, abund, phenotypes):
    global scaffold_name, scaf2sp, abundance, pheno_df
    scaffold_name, scaf2sp, abundance, pheno_df = scaffold, mapping, abund, phenotypes


def log_failure(snp_file, reason, detail=''):
    print(f"{snp_file.name}\t{reason}\t{detail}", file=sys.stderr, flush=True)


def process_snp(snp_file):
    scaffold = scaffold_name
    try:
        filename = os.path.basename(snp_file)
        if not filename.startswith(scaffold + "-"):
            log_failure(snp_file, "filename_mismatch", f"expected prefix {scaffold}")
            return None
        pos = filename.replace(f"{scaffold}-", "").replace(".txt", "")
        species = scaf2sp.get(scaffold)
        if not species:
            log_failure(snp_file, "no_species", f"scaffold {scaffold} not in map")
            return None

        df = pd.read_csv(snp_file, sep='\t', dtype={'spid': str, 'family_sf_id': str})
        df['spid'] = normalize_id(df['spid'])

        # ----- Ensure lgRA column -----
        if 'lgRA' not in df.columns:
            if species not in abundance.index:
                log_failure(snp_file, "species_no_abundance", f"species {species} not in abundance file")
                return None
            df['lgRA'] = df['spid'].map(abundance.loc[species])
        if df['lgRA'].isna().all():
            log_failure(snp_file, "all_lgRA_NA", f"species {species}")
            return None

        missing = [c for c in COVARIATES if c not in df.columns]
        if missing:
            df = df.merge(pheno_df[['spid'] + missing], on='spid', how='left', validate='many_to_one')

        # Pooled discovery reads set the major allele; ties follow the original column order.
        return {"scaffold": scaffold, "position": pos, **fit_counts(df)}
    except Exception as e:
        log_failure(snp_file, type(e).__name__, str(e)[:200])
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scaffold", required=True)
    parser.add_argument("--snp-dir", type=Path, required=True, help="Parent of scaffold directories")
    parser.add_argument("--species-map", type=Path, required=True)
    parser.add_argument("--abundance", type=Path, required=True, help="Log10 relative abundance matrix")
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    files = sorted((args.snp_dir / args.scaffold).glob(f"{args.scaffold}-*.txt"))
    if not files:
        parser.error("No SNP files found for this scaffold.")
    mapping = species_mapping(args.species_map)
    if args.scaffold not in mapping.index:
        parser.error("Check the scaffold identifiers in the species map.")
    species = mapping[args.scaffold]
    abund = pd.read_csv(args.abundance, sep="\t", index_col=0)
    abund = abund.loc[abund.index == species]
    if not abund.index.is_unique:
        parser.error("Duplicate species in abundance matrix.")
    phenotypes = pd.read_csv(args.metadata, sep="\t", dtype={"spid": str, "family_sf_id": str})
    if "spid" not in phenotypes or phenotypes["spid"].duplicated().any():
        parser.error("Metadata must contain a unique spid per sample.")
    phenotypes["spid"] = normalize_id(phenotypes["spid"])
    initargs = (args.scaffold, mapping.to_dict(), abund, phenotypes)
    with mp.Pool(args.workers, initializer=init_worker, initargs=initargs) as pool:
        results = [row for row in pool.imap(process_snp, files, chunksize=10) if row is not None]
    if not results:
        raise SystemExit("No SNP returned an estimate; see stderr.")
    out = pd.DataFrame(results)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output_dir / f"results_{args.scaffold}.tsv", sep="\t", index=False)
    print(f"Files: {len(files)}, returned: {len(out)}, models: {out.model_type.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
