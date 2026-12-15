"""Plot all random-set counts, not individual discovery MWAS records."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def transform_x(x):
    """Retain the piecewise axis used for the random-set comparison."""
    x = np.asarray(x, dtype=float)
    return np.where(x <= 5, x / 5, np.where(x <= 40, 1 + (x - 5) / 35, 2 + (x - 40) / 20))


def count_events(values):
    values = np.asarray(values, dtype=float)
    if (not values.size or not np.isfinite(values).all() or (values < 0).any()
            or (values != np.floor(values)).any()):
        raise ValueError("Expected nonnegative integer counts, one per random set.")
    return np.unique(values.astype(int), return_counts=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="TSV with significant_count")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/extended_data"))
    parser.add_argument("--observed", type=int, default=66, help="Observed validated count")
    parser.add_argument("--expected-sets", type=int, help="Check the number of random sets")
    args = parser.parse_args()
    data = pd.read_csv(args.input, sep="\t", usecols=["significant_count"])
    x, counts = count_events(data["significant_count"])
    if args.observed < 0 or (args.expected_sets is not None and counts.sum() != args.expected_sets):
        parser.error("Check the observed count and the number of random sets.")
    print(f"Random sets: {counts.sum():,}; at or above observed: {counts[x >= args.observed].sum():,}")
    plt.rcParams.update({"font.family": "Arial", "font.size": 12, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(10, 6))
    pos = transform_x(x)
    # Widths must change with the axis scale so that adjacent counts do not overlap.
    ax.bar(pos, counts, width=transform_x(x + 1) - pos, align="edge", color="blue",
           edgecolor="none", label="Random SNP sets")
    ax.axvline(float(transform_x(args.observed)), color="red", linestyle="--", linewidth=2,
               label="Observed validated SNPs")
    end = max(args.observed, int(x.max()))
    ticks = sorted({0, args.observed, *[t for t in (5, 40, 60, end)
                                     if t <= end and abs(transform_x(t) - transform_x(args.observed)) > 0.16]})
    ax.set_xticks(transform_x(ticks), ticks)
    ax.set_xlim(0, float(transform_x(end + 1)) + 0.08)
    ax.set_ylim(0, counts.max() * 1.1)
    ax.set_xlabel("Number of significant SNPs")
    ax.set_ylabel("Number of random sets")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.02), frameon=False)
    fig.tight_layout()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(args.output_dir / f"Extended Data Fig. 7.{ext}", dpi=600, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
