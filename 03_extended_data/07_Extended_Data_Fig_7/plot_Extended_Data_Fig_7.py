import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os   # Create output directories and resolve paths

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = 12

file_path = r"inputs/discovery_snp_mwas.tsv"
data = pd.read_csv(file_path, sep='\t')

significant_counts = data['significant_count']

# ---------------------------
# Piecewise x-axis transformation
# 0–5   → 0–1
# 5–40  → 1–2
# 40–60 → 2–3
# Above 60, extrapolate using the 40-60 segment.
# ---------------------------
def transform_x(x):
    x = np.array(x)
    out = np.zeros_like(x, dtype=float)

    mask1 = (x >= 0) & (x <= 5)
    out[mask1] = x[mask1] / 5

    mask2 = (x > 5) & (x <= 40)
    out[mask2] = 1 + (x[mask2] - 5) / 35

    mask3 = (x > 40)
    out[mask3] = 2 + (x[mask3] - 40) / 20

    return out

# histogram
counts, bins = np.histogram(significant_counts, bins=np.arange(0, 61, 1))
x_positions = np.arange(0, 60)

x_transformed = transform_x(x_positions)

# ---------------------------
# Plot the histogram
# ---------------------------
fig, ax = plt.subplots(figsize=(10, 6))

# Use the bin width in transformed coordinates for adjacent bars.
bar_width = transform_x(1) - transform_x(0)

ax.bar(x_transformed, counts,
       width=bar_width,
       align='edge',
       color='blue',
       edgecolor='none',
       label='Random SNP Choice')

# Observed count (66)
ax.axvline(transform_x(66), color='red', linestyle='--', linewidth=2,
           label='MWAS Replication')

# Axis settings
xticks_real = [0, 5, 40, 60, 66]
xticks_display = transform_x(xticks_real)

ax.set_xticks(xticks_display)
ax.set_xticklabels(xticks_real)

ax.set_xlim(0, transform_x(66))
ax.set_ylim(0, max(counts) * 1.1)

ax.set_xlabel("Number of Significant SNPs")
ax.set_ylabel("Number of Events")
ax.set_title("Significant SNP Count Distribution")

# Legend
ax.legend(loc='lower right',
          bbox_to_anchor=(1.0, 1.02),
          borderaxespad=0,
          frameon=False)

# Plot borders
for spine in ax.spines.values():
    spine.set_color('black')
    spine.set_linewidth(1)

plt.tight_layout()

# ---------------------------
# Export high-resolution figures
# ---------------------------
output_dir = r"outputs/extended_data"
os.makedirs(output_dir, exist_ok=True)  # Create the output directory if needed

png_path = os.path.join(output_dir, "Extended Data Fig. 7.png")
pdf_path = os.path.join(output_dir, "Extended Data Fig. 7.pdf")

plt.savefig(png_path, dpi=600, bbox_inches='tight')
plt.savefig(pdf_path, bbox_inches='tight')  # Export the vector PDF

plt.show()
