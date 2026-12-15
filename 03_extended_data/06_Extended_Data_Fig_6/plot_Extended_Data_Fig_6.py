"""Standalone effect-size scatter plot for the 66 replicated SNPs.

Examples
--------
python plot_Extended_Data_Fig_6.py
python plot_Extended_Data_Fig_6.py --input "Additional file 2.xlsx"
python plot_Extended_Data_Fig_6.py --input "validated_snp_effect_sizes.tsv"
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

try:
    from scipy.stats import pearsonr
except ImportError:  # pragma: no cover - fallback for minimal Python environments
    pearsonr = None


NEGATIVE = "#2F6B8A"
POSITIVE = "#C44E52"
DARK = "#24272A"
MID_GREY = "#8A8F94"
LIGHT_GREY = "#D5D8DB"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot discovery versus validation coefficients for replicated SNPs."
    )
    parser.add_argument(
        "--input",
        type=Path,
        help="S1-S8 workbook (sheet S4_SNP_MWAS) or TSV of 66 validated SNPs.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Directory for PDF and PNG output (default: script directory).",
    )
    return parser.parse_args()


def find_input_file(explicit_path: Path | None) -> Path:
    if explicit_path is not None:
        path = explicit_path.expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"Input file does not exist: {path}")
        return path

    inputs = Path(__file__).resolve().parents[2] / "inputs"
    for name in ("Additional file 2.xlsx", "Supplementary_Tables_S1-S8.xlsx"):
        path = inputs / name
        if path.is_file():
            return path
    raise FileNotFoundError("Provide --input or place Additional file 2.xlsx in inputs/.")


def load_data(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".xlsx":
        data = pd.read_excel(path, sheet_name="S4_SNP_MWAS", header=4)
        validated = data["Validation"].astype(str).str.strip().str.lower().isin(["true", "1", "1.0"])
        data = data.loc[validated].rename(columns={
            "Discovery_Coefficient": "coef_discovery",
            "Validation_Coefficient": "coef_validation",
        })
    else:
        data = pd.read_csv(path, sep="\t")
    required = {"SNP", "coef_discovery", "coef_validation"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")

    data = data.copy()
    for column in ("coef_discovery", "coef_validation"):
        data[column] = pd.to_numeric(data[column], errors="coerce")
    identifiers = data["SNP"].fillna("").astype(str).str.strip()
    if len(data) != 66 or identifiers.eq("").any() or identifiers.nunique() != 66:
        raise ValueError("Expected exactly 66 distinct validated SNPs.")
    if not np.isfinite(data[["coef_discovery", "coef_validation"]].to_numpy(dtype=float)).all():
        raise ValueError("Missing or invalid coefficient for a validated SNP.")
    return data


def set_journal_style() -> None:
    installed = {item.name for item in font_manager.fontManager.ttflist}
    font = "Arial" if "Arial" in installed else "DejaVu Sans"
    plt.rcParams.update(
        {
            "font.family": font,
            "font.size": 8.5,
            "axes.labelsize": 9,
            "axes.titlesize": 10,
            "axes.linewidth": 0.8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )


def plot_scatter(data: pd.DataFrame, output_dir: Path) -> tuple[Path, Path]:
    set_journal_style()
    output_dir.mkdir(parents=True, exist_ok=True)

    x = data["coef_discovery"].to_numpy(dtype=float)
    y = data["coef_validation"].to_numpy(dtype=float)
    positive = x > 0
    if pearsonr is not None:
        pearson_r, pearson_p = pearsonr(x, y)
        pearson_r = float(pearson_r)
        pearson_p = float(pearson_p)
    else:
        pearson_r = float(np.corrcoef(x, y)[0, 1])
        pearson_p = float("nan")

    max_abs = max(float(np.max(np.abs(x))), float(np.max(np.abs(y))))
    axis_limit = np.ceil(max_abs * 1.08 * 2) / 2

    fig, ax = plt.subplots(figsize=(4.25, 4.05))
    ax.plot(
        [-axis_limit, axis_limit],
        [-axis_limit, axis_limit],
        color=MID_GREY,
        linewidth=1.0,
        linestyle=(0, (3, 2)),
        zorder=1,
    )

    ax.scatter(
        x[~positive],
        y[~positive],
        s=29,
        color=NEGATIVE,
        edgecolor="white",
        linewidth=0.45,
        alpha=0.9,
        zorder=3,
        label="Negative effect",
    )
    ax.scatter(
        x[positive],
        y[positive],
        s=29,
        color=POSITIVE,
        edgecolor="white",
        linewidth=0.45,
        alpha=0.9,
        zorder=3,
        label="Positive effect",
    )

    ax.set(
        xlim=(-axis_limit, axis_limit),
        ylim=(-axis_limit, axis_limit),
        xlabel="Effect estimate in discovery cohort",
        ylabel="Effect estimate in validation cohort",
    )
    ax.set_aspect("equal", adjustable="box")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out")

    ax.text(
        0.97,
        0.05,
        f"$n$ = {len(data)} SNPs\nPearson $r$ = {pearson_r:.2f}\n"
        f"Pearson $p$ = {pearson_p:.2e}" if np.isfinite(pearson_p) else
        f"$n$ = {len(data)} SNPs\nPearson $r$ = {pearson_r:.2f}\nPearson $p$ = NA",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        color=DARK,
        linespacing=1.35,
    )
    ax.legend(
        loc="upper left",
        frameon=False,
        fontsize=7.5,
        handletextpad=0.45,
        borderaxespad=0.25,
    )

    fig.tight_layout(pad=1.0)
    png_path = output_dir / "Extended_Data_Fig_6_effect_size_scatter.png"
    pdf_path = output_dir / "Extended_Data_Fig_6_effect_size_scatter.pdf"
    fig.savefig(png_path, dpi=600, bbox_inches="tight")
    fig.savefig(pdf_path, dpi=600, bbox_inches="tight")
    plt.close(fig)
    return png_path, pdf_path


def main() -> None:
    args = parse_args()
    input_path = find_input_file(args.input)
    data = load_data(input_path)
    png_path, pdf_path = plot_scatter(data, args.output_dir.resolve())
    print(f"Input: {input_path}")
    print(f"Unique SNPs: {data['SNP'].nunique()}")
    print(f"PNG: {png_path}")
    print(f"PDF: {pdf_path}")


if __name__ == "__main__":
    main()
