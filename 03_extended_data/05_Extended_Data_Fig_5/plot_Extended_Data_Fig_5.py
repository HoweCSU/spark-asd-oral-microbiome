#!/usr/bin/env python3
"""Export the Manhattan and Q-Q plots as PDFs and 600 dpi PNGs.

Requirements: NumPy, pandas, and Matplotlib. Examples:
    python plot_Extended_Data_Fig_5.py
    python plot_Extended_Data_Fig_5.py --input data.tsv --genes snp-gene.txt --outdir results
Pass --input to override the default input. By default, figures are saved next to this script.
Use --write-tables to export both compressed tables. Use --interactive to drag gene labels and press S to save.
"""

import argparse
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path

import matplotlib
if "--interactive" not in sys.argv:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import gridspec
from matplotlib.ticker import FuncFormatter

DEFAULT_INPUT = Path(os.environ.get("MWAS_INPUT_TSV", "inputs/discovery_snp_mwas.tsv"))
FIGURE_IN = 7.3
PNG_DPI = 600
JOIN, TAIL_SCALE = 10.0, 0.74  # Compression above the Q-Q axis join

# Manhattan plot settings
ALPHA = 0.05
SPLIT_NEGLOG = 18.0
UPPER_VISUAL_RATIO = 0.618
MAX_Y = SPLIT_NEGLOG * (1.0 + UPPER_VISUAL_RATIO)
ZERO_Y = MAX_Y + 1.25  # Reserved for exact zero outputs, not a numeric significance level.
TAXONOMY = ["Class", "Order", "Family", "Genus", "Species"]
CHUNK_SIZE = 200_000


def compress_neglogp(neglogp, split=SPLIT_NEGLOG, upper_ratio=UPPER_VISUAL_RATIO):
    """
    Piecewise transform:
    0..split keeps linear distance on -log10 scale;
    split..inf is compressed into a segment with visual length
    upper_ratio * split.
    """
    neglogp = np.asarray(neglogp, dtype=float)
    out = neglogp.copy()
    tail = neglogp > split
    out[tail] = split + split * upper_ratio * (1.0 - np.exp(-(neglogp[tail] - split) / split))
    return out


def p_to_y(p_values):
    p_values = np.asarray(p_values, dtype=float)
    with np.errstate(divide="ignore"):
        neglogp = -np.log10(p_values)
    y = compress_neglogp(neglogp)
    y[p_values == 0] = ZERO_Y
    return y


def y_to_p(y_values):
    y_values = np.asarray(y_values, dtype=float)
    split = SPLIT_NEGLOG
    neglogp = y_values.copy()
    tail = y_values > split
    # Inverse of split + split*upper_ratio*(1-exp(-(x-split)/split))
    ratio = np.clip(1.0 - (y_values[tail] - split) / (split * UPPER_VISUAL_RATIO), 1e-14, 1.0)
    neglogp[tail] = split - split * np.log(ratio)
    return 10.0 ** (-neglogp)


def sci_tick_formatter(y, pos):
    if y == ZERO_Y:
        return "P = 0"
    p = float(y_to_p([y])[0])
    if p <= 0 or not np.isfinite(p):
        return ""
    exp = int(np.round(np.log10(p)))
    return r"$10^{%d}$" % exp


def format_sci_times_10(p, decimals=1):
    if p <= 0 or not np.isfinite(p):
        return "NA"
    exp = int(np.floor(np.log10(p)))
    mant = p / (10 ** exp)
    return rf"${mant:.{decimals}f}\times10^{{{exp}}}$"





def read_inputs(path, gene_path, expected_count=None):
    labels = pd.read_csv(gene_path, sep="\t", dtype=str)
    if labels["SNP"].isna().any() or labels["SNP"].duplicated().any():
        raise ValueError("Missing or duplicate SNP in the gene annotation table.")
    gene_map = dict(zip(labels["SNP"], labels["gene"]))
    categorical = TAXONOMY + ["scaffold"]
    columns = ["scaffold", "position", "pvalue"] + TAXONOMY
    frame = pd.read_csv(path, sep="\t", usecols=columns, float_precision="round_trip",
                        dtype={key: "category" for key in categorical})
    for key in categorical:
        frame[key] = frame[key].cat.reorder_categories(sorted(frame[key].cat.categories))
    frame["position"] = pd.to_numeric(frame["position"], errors="coerce")
    frame["pvalue"] = pd.to_numeric(frame["pvalue"], errors="coerce")
    p = frame["pvalue"].to_numpy(dtype=float)
    if not p.size or (expected_count is not None and len(p) != expected_count):
        raise ValueError(f"Found {len(p):,} input rows; expected {expected_count or 'a nonempty table'}.")
    invalid = int(np.count_nonzero(~np.isfinite(p) | (p < 0) | (p > 1)))
    if invalid:
        raise ValueError(f"{invalid:,} missing or invalid P values. Supply the complete MWAS table.")
    pos = frame["position"].to_numpy()
    if (frame["scaffold"].isna().any() or not np.isfinite(pos).all()
            or (pos < 0).any() or (pos != np.floor(pos)).any()):
        raise ValueError("Missing or invalid scaffold or position.")
    frame["position"] = pos.astype(np.int64)
    if frame.duplicated(["scaffold", "position"]).any():
        raise ValueError("Duplicate scaffold-position pairs; supply one row per tested SNP.")
    qq_p = np.sort(p)
    bonf_p = ALPHA / len(p)
    print(f"Input rows: {len(p):,}; reported zeros: {np.count_nonzero(p == 0):,}; "
          f"Bonferroni = 0.05/{len(p):,} = {bonf_p:.10g}")

    # Build SNP IDs only for candidates to limit memory use.
    positions = {int(key.rsplit("-", 1)[1]) for key in gene_map}
    candidate = frame["position"].isin(positions)
    ids = frame.loc[candidate, "scaffold"].astype(str) + "-" + frame.loc[candidate, "position"].astype(str)
    frame["is_validation"] = False
    frame.loc[candidate, "is_validation"] = ids.isin(gene_map).to_numpy()
    frame["is_sig"] = frame["pvalue"] < bonf_p
    if frame["is_validation"].sum() != len(gene_map):
        raise ValueError("Some annotated SNPs are absent from the MWAS input.")
    if (frame["is_validation"] & ~frame["is_sig"]).any():
        raise ValueError("Annotated SNPs include sites below the required discovery significance.")
    frame = frame.sort_values(TAXONOMY + ["scaffold", "position"], ignore_index=True)
    frame["x"] = np.arange(len(frame))
    frame["y_plot"] = p_to_y(frame["pvalue"].to_numpy())
    print(f"Manhattan sites: {len(frame):,}; significant: {frame['is_sig'].sum():,}; "
          f"validated: {frame['is_validation'].sum():,}; unique SNPs in the annotation table: {len(gene_map):,}.")
    return qq_p, frame, bonf_p, gene_map


def export_tables(frame, output_dir):
    """Write two optional tables, generating SNP IDs and derived columns in chunks."""
    base_cols = ["scaffold", "position", "pvalue"] + TAXONOMY + ["SNP", "is_validation", "is_sig"]
    for significant_only, name in [(False, "all_sites"), (True, "significant")]:
        rows = frame.loc[frame["is_sig"]] if significant_only else frame
        out = output_dir / ("snp_n455_maf_99_nomiss_bonf_" + name + "_style_matched.tsv.gz")
        with gzip.open(out, "wt", encoding="utf-8", newline="", compresslevel=4) as handle:
            for start in range(0, max(len(rows), 1), CHUNK_SIZE):
                part = rows.iloc[start:start + CHUNK_SIZE].copy()
                part["SNP"] = part["scaffold"].astype(str) + "-" + part["position"].astype(str)
                cols = base_cols
                if not significant_only:
                    with np.errstate(divide="ignore"):
                        part["neglogp"] = -np.log10(part["pvalue"])
                    cols = base_cols + ["neglogp", "y_plot", "x"]
                part.to_csv(handle, sep="\t", columns=cols, index=False, header=(start == 0))
        print(f"Wrote {out}")




def band_label_fits(ax_band, label, x0, x1, fontsize=10):
    band_width = max(1.0, float(x1 - x0))
    x_min, x_max = ax_band.get_xlim()
    x_range = max(1.0, x_max - x_min)

    axis_px = (
        ax_band.get_position().width
        * ax_band.figure.get_figwidth()
        * ax_band.figure.dpi
    )
    if axis_px <= 0:
        return False

    data_per_px = x_range / axis_px
    text_px = len(str(label)) * fontsize * 0.62 + 12.0
    need_data = text_px * data_per_px
    return band_width >= need_data




def smooth_y(z):
    """Use a linear scale from 0 to 10 and a smooth inverse hyperbolic sine transform above 10."""
    z = np.asarray(z, dtype=np.float64)
    y = z.copy()
    upper = z > JOIN
    y[upper] = JOIN + TAIL_SCALE * np.arcsinh((z[upper] - JOIN) / TAIL_SCALE)
    return y


def prepare_qq(p):
    """Use every sorted P value, including ties and values reported as zero."""
    if not p.size or not np.isfinite(p).all() or p[0] < 0 or p[-1] > 1 or (p[1:] < p[:-1]).any():
        raise ValueError("Expected sorted P values in [0, 1].")
    expected = -np.log10(np.arange(1, p.size + 1, dtype=np.float64) / p.size)
    zeros = int(np.searchsorted(p, 0, side="right"))
    ticks = [0, 2, 4, 6, 8, 10, 20, 40, 80, 160, 320]
    y = np.empty_like(expected)
    y[zeros:] = smooth_y(-np.log10(p[zeros:]))
    upper = float(smooth_y(ticks[-1]))
    if zeros:
        upper += 0.65
        y[:zeros] = upper
    xmax = np.ceil(expected[0] * 10) / 10 + 0.15
    return expected, y, xmax, upper + 0.25, ticks


def draw_points(ax, x, y, *, label=None, **style):
    """Rasterize only the dense point layer. Do not thin, bin or merge markers."""
    if len(x) != len(y):
        raise ValueError("Mismatched x/y lengths.")
    drawn = 0
    for start in range(0, len(x), CHUNK_SIZE):
        part = slice(start, start + CHUNK_SIZE)
        line, = ax.plot(x[part], y[part], linestyle="none", marker="o", rasterized=True,
                        label=label if start == 0 else "_nolegend_", **style)
        drawn += len(line.get_xdata())
    if drawn != len(x):
        raise RuntimeError("Point count mismatch.")
    return drawn


def draw_qq_and_save(x, y, xmax, ymax, ticks, output_dir, zeros=0):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "stixsans",
        "pdf.fonttype": 42,
        "text.color": "#171717",
        "axes.labelcolor": "#171717",
    })
    fig = plt.figure(figsize=(FIGURE_IN, FIGURE_IN), facecolor="white")
    ax = fig.add_axes([0.1465, 0.130, 0.8245, 0.8245])
    ref = np.linspace(0, xmax, 1001)
    ax.plot(ref, smooth_y(ref), color="#D73027", linewidth=0.9,
            linestyle=(0, (5, 4)), zorder=1)
    count = draw_points(ax, x, y, markersize=1.35, markeredgewidth=0, color="#171717", zorder=2)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_xticks(np.arange(int(xmax) + 1))
    positions = list(smooth_y(ticks))
    labels = [str(t) for t in ticks]
    if zeros:
        positions.append(y[0])
        labels.append("P = 0")
    ax.set_yticks(positions, labels)
    ax.set_xlabel(r"Expected $-\log_{10}(P)$", fontsize=12.6, labelpad=10)
    ax.set_ylabel(r"Observed $-\log_{10}(P)$", fontsize=12.6, labelpad=13)
    ax.tick_params(direction="out", length=4, width=0.65, colors="#171717",
                   labelsize=11.4, pad=6, top=False, right=False)
    for spine in ax.spines.values():
        spine.set_linewidth(0.65)
        spine.set_color("#171717")
    ax.text(0.035, 0.965, f"SNP count = {count:,}",
            transform=ax.transAxes, ha="left", va="top", fontsize=9.8)

    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        for ext in ("pdf", "png"):
            path = output_dir / f"qq_upper_compressed.{ext}"
            fig.savefig(path, dpi=PNG_DPI, facecolor="white")
            print(f"Wrote {path.resolve()}")
    finally:
        plt.close(fig)

def annotate_validation_genes(ax_main, validation_group, validation_snp_to_gene, y_top, y_floor):
    """Lay out draggable labels in the final axes rectangle, preserving SNP anchors."""
    from matplotlib.font_manager import FontProperties

    if validation_group.empty:
        return []
    fig = ax_main.figure
    renderer = fig.canvas.get_renderer()
    bounds = ax_main.get_window_extent(renderer)
    pixels_per_pt = fig.dpi / 72
    font = FontProperties(size=8.5, weight="bold")
    pad = 2.0 * pixels_per_pt
    stars = ax_main.transData.transform(validation_group[["x", "y_plot"]].to_numpy())
    # Clearance around a 150 pt² star, including its stroke.
    star_radius = 7.0 * pixels_per_pt
    # Place long labels first so short names can fill the remaining openings.
    labels = []
    for row, anchor in zip(validation_group.itertuples(index=False), stars):
        gene = validation_snp_to_gene.get(row.SNP)
        if pd.isna(gene) or str(gene).strip().lower() in ("", "nan"):
            continue
        name = str(gene).strip()
        width, _, _ = renderer.get_text_width_height_descent(name, font, ismath=False)
        labels.append((width, name, (row.x, row.y_plot), anchor))
    labels.sort(key=lambda item: -item[0])

    top = min(bounds.y1, ax_main.transData.transform((ax_main.get_xlim()[0], y_top))[1])
    floor = ax_main.transData.transform((ax_main.get_xlim()[0], y_floor))[1]
    step = 4.0 * pixels_per_pt
    gx, gy = np.meshgrid(np.arange(bounds.x0, bounds.x1, step),
                         np.arange(floor, top, step))
    candidates_x, candidates_y = gx.ravel(), gy.ravel()
    occupied = []
    annotations = []
    for width, name, data_xy, (sx, sy) in labels:
        half_w = width / 2 + pad
        half_h = font.get_size_in_points() * pixels_per_pt * 0.6 + pad
        inside = ((candidates_x >= bounds.x0 + half_w) & (candidates_x <= bounds.x1 - half_w)
                  & (candidates_y >= floor + half_h) & (candidates_y <= top - half_h))
        cx, cy = candidates_x[inside], candidates_y[inside]
        if not len(cx):
            raise ValueError(f"Axes too small for gene label {name!r}.")
        blocked = np.zeros(len(cx), dtype=np.int32)
        for left, right, bottom, upper in occupied:
            blocked += ((cx + half_w > left) & (cx - half_w < right)
                        & (cy + half_h > bottom) & (cy - half_h < upper))
        covered_stars = np.zeros(len(cx), dtype=np.int32)
        for px, py in stars:
            covered_stars += ((abs(cx - px) <= half_w + star_radius)
                              & (abs(cy - py) <= half_h + star_radius))
        # Prefer nearby positions slightly above the marker when equally clear.
        distance = (cx - sx) ** 2 + (cy - sy - 9 * pixels_per_pt) ** 2
        i = np.lexsort((distance, covered_stars, blocked))[0]
        x, y = cx[i], cy[i]
        occupied.append((x - half_w, x + half_w, y - half_h, y + half_h))
        label_pos = ax_main.transAxes.inverted().transform((x, y))
        ann = ax_main.annotate(name, xy=data_xy, xycoords="data",
                               xytext=label_pos, textcoords="axes fraction",
                               fontproperties=font, color="red", ha="center", va="center",
                               arrowprops=dict(arrowstyle="-", lw=0.65, color="red",
                                               shrinkA=1.0, shrinkB=2.0),
                               zorder=7)
        ann.draggable()
        annotations.append(ann)
    return annotations

def draw_manhattan(df_plot, bonf_p, validation_snp_to_gene, output_dir, interactive):
    fig = plt.figure(figsize=(15, 10))
    gs = gridspec.GridSpec(
        nrows=7,
        ncols=1,
        height_ratios=[4, 0.06, 0.12, 0.12, 0.12, 0.12, 0.12],
    )
    ax_main = fig.add_subplot(gs[0])
    margin = max(1, len(df_plot) * 0.008)
    ax_main.set_xlim(-margin, df_plot["x"].max() + margin)
    zeros = int(df_plot["pvalue"].eq(0).sum())
    top = ZERO_Y if zeros else MAX_Y
    ax_main.set_ylim(0, top + 0.7)

    # Group definition aligned to reference style.
    validation_group = df_plot.loc[df_plot["is_validation"]].copy()
    validation_group["SNP"] = validation_group["scaffold"].astype(str) + "-" + validation_group["position"].astype(str)
    non_validation_sig_group = df_plot.loc[(~df_plot["is_validation"]) & df_plot["is_sig"], ["x", "y_plot"]]
    non_validation_nonsig_group = df_plot.loc[(~df_plot["is_validation"]) & (~df_plot["is_sig"]), ["x", "y_plot"]]

    if len(validation_group) + len(non_validation_sig_group) + len(non_validation_nonsig_group) != len(df_plot):
        raise RuntimeError("Manhattan marker count mismatch.")
    print(f"Validation SNP count in plot: {len(validation_group)}")
    print(f"Non-validation Bonf-significant count in plot: {len(non_validation_sig_group)}")
    print(f"Non-validation non-significant count in plot: {len(non_validation_nonsig_group)}")

    # First draw light significant points.
    if len(non_validation_sig_group) > 0:
        ax_main.scatter(
            non_validation_sig_group["x"],
            non_validation_sig_group["y_plot"],
            s=10,
            c="lightgray",
            edgecolors="none",
            alpha=0.75,
            zorder=1,
            label="Significant SNPs",
            rasterized=True,
        )

    # Then deep black non-significant points.
    if len(non_validation_nonsig_group) > 0:
        # Reuse a round marker for efficient rendering of nonsignificant sites.
        draw_points(ax_main, non_validation_nonsig_group["x"].to_numpy(),
                     non_validation_nonsig_group["y_plot"].to_numpy(),
                     markersize=np.sqrt(8), color="black",
                     markeredgewidth=0.2, label="Non-significant SNPs", zorder=3)

    # Validation SNPs as bold black stars with red gene labels.
    if len(validation_group) > 0:
        ax_main.scatter(
            validation_group["x"],
            validation_group["y_plot"],
            s=150,
            c="black",
            marker="*",
            edgecolors="black",
            linewidth=1.0,
            alpha=1.0,
            zorder=5,
            label="Validation SNPs",
        )


    # Bonferroni line (scientific notation).
    bonf_y = float(p_to_y([bonf_p])[0])
    ax_main.axhline(
        y=bonf_y,
        color="red",
        linestyle="--",
        linewidth=1,
        label=rf"Bonferroni (p={format_sci_times_10(bonf_p, decimals=2)})",
    )

    ax_main.set_ylabel("P value", fontsize=12, fontfamily="Arial")

    # Tick rule:
    # 10^0 to 10^-20: every 4 orders
    # below 10^-20: every 8 orders
    tick_exponents = list(range(0, -21, -4)) + list(range(-28, -61, -8))
    tick_ps = [10.0 ** exp for exp in tick_exponents]
    tick_ys = [float(p_to_y([p])[0]) for p in tick_ps]
    tick_ys = [y for y in tick_ys if 0 <= y <= MAX_Y]
    if zeros:
        tick_ys.append(ZERO_Y)
    ax_main.set_yticks(tick_ys)
    ax_main.yaxis.set_major_formatter(FuncFormatter(sci_tick_formatter))

    # Legend deduplication.
    handles, labels = ax_main.get_legend_handles_labels()
    seen = set()
    new_handles = []
    new_labels = []
    for h, l in zip(handles, labels):
        if l not in seen:
            new_handles.append(h)
            new_labels.append(l)
            seen.add(l)
    ax_main.legend(
        new_handles,
        new_labels,
        loc="lower center",
        bbox_to_anchor=(0.0, 1.02, 1.0, 0.0),
        ncol=max(1, len(new_labels)),
        mode="expand",
        frameon=False,
        prop={"family": "Arial"},
        borderaxespad=0.0,
        handletextpad=0.6,
        columnspacing=1.2,
    )

    ax_main.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    for tick in ax_main.get_xticklabels():
        tick.set_fontname("Arial")
    for tick in ax_main.get_yticklabels():
        tick.set_fontname("Arial")

    # Taxonomy color bars (same style block as reference code).
    taxonomic_levels = ["Class", "Order", "Family", "Genus", "Species"]
    for i, lvl in enumerate([c for c in taxonomic_levels[::-1] if c in df_plot.columns]):
        ax_band = fig.add_subplot(gs[i + 2])
        ax_band.set_xlim(ax_main.get_xlim())
        ax_band.set_ylim(0, 1)
        ax_band.axis("off")

        grp = df_plot.groupby(lvl, observed=True)["x"].agg(["min", "max"]).reset_index()
        grp = grp.dropna(subset=[lvl]).sort_values("min").reset_index(drop=True)
        cmap = plt.get_cmap("rainbow")
        norm_positions = np.linspace(0, 1, len(grp)) if len(grp) > 0 else []

        for idx, row in grp.iterrows():
            x0 = int(row["min"])
            x1 = int(row["max"])
            color = cmap(norm_positions[idx]) if len(norm_positions) > 0 else None
            ax_band.barh(y=0.5, width=max(1, x1 - x0), left=x0, height=1.0, color=color, edgecolor="black", linewidth=0.5)

            if (x1 - x0) > 0:
                label = str(row[lvl]).strip()
                if label and band_label_fits(ax_band, label, x0, x1, fontsize=10):
                    ax_band.text(
                        (x0 + x1) / 2,
                        0.5,
                        label,
                        va="center",
                        ha="center",
                        fontsize=10,
                        rotation=0,
                        color="black",
                        fontfamily="Arial",
                    )
        ax_band.text(-margin, 0.5, lvl.capitalize(), va="center", ha="right", fontsize=10, weight="bold", fontfamily="Arial")

    fig.subplots_adjust(left=0.09, right=0.985, top=0.925, bottom=0.045, hspace=0)
    annotate_validation_genes(ax_main, validation_group, validation_snp_to_gene,
                              y_top=top + 0.25, y_floor=bonf_y)




    def save_manhattan():
        for ext in ("pdf", "png"):
            path = output_dir / f"manhattan.{ext}"
            fig.savefig(path, dpi=PNG_DPI, facecolor="white")
            print(f"Wrote {path.resolve()}")
        summary = {
            "tested": len(df_plot),
            "markers": len(validation_group) + len(non_validation_sig_group) + len(non_validation_nonsig_group),
            "reported_zeros": zeros,
            "bonferroni_significant": int(df_plot["is_sig"].sum()),
            "validated": sorted(validation_group["SNP"].tolist()),
            "pdf_sha256": hashlib.sha256((output_dir / "manhattan.pdf").read_bytes()).hexdigest(),
        }
        (output_dir / "manhattan.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    try:
        save_manhattan()
        if interactive:
            def on_key(event):
                if event.key in ("s", "S"):
                    save_manhattan()
            fig.canvas.mpl_connect("key_press_event", on_key)
            print("Drag the red gene labels and press S to update the Manhattan PDF and PNG.")
            plt.show()
    finally:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Input TSV with taxonomy columns")
    parser.add_argument("--expected-count", type=int, help="Fail if the input does not have this many unique SNPs")
    parser.add_argument("--genes", type=Path, help="Gene annotation TSV with SNP and gene columns (default: snp-gene.txt next to the input)")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--write-tables", action="store_true", help="Also export the two gzip-compressed TSV files")
    parser.add_argument("--interactive", action="store_true", help="Open the interactive window to reposition gene labels")
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    gene_path = args.genes if args.genes else args.input.parent / "snp-gene.txt"
    qq_p, frame, bonf_p, gene_map = read_inputs(args.input, gene_path, args.expected_count)
    x, y, xmax, ymax, ticks = prepare_qq(qq_p)
    print(f"Q-Q plot: {x.size:,} markers; the interval 0-10 occupies {100 * JOIN / ymax:.2f}% of the plot height.")
    with plt.rc_context():
        draw_qq_and_save(x, y, xmax, ymax, ticks, args.outdir, int(np.count_nonzero(qq_p == 0)))
    del qq_p, x, y
    if args.write_tables:
        export_tables(frame, args.outdir)
    with plt.rc_context({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "pdf.fonttype": 42}):
        draw_manhattan(frame, bonf_p, gene_map, args.outdir, args.interactive)


if __name__ == "__main__":
    main()

