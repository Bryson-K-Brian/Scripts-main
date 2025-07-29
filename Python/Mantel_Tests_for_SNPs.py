import argparse
import pandas as pd
import numpy as np
from skbio.stats.distance import mantel, DistanceMatrix

# Parse command-line arguments
parser = argparse.ArgumentParser(description="Run Mantel tests between SNP distances and metadata-derived distances.")
parser.add_argument("--snp_matrix", required=True, help="Path to SNP distance matrix (TSV)")
parser.add_argument("--metadata", required=True, help="Path to sample metadata CSV")
parser.add_argument("--output_prefix", default="mantel_results", help="Prefix for output plots")
args = parser.parse_args()

# Load the SNP distance matrix
snp_matrix = pd.read_csv(args.snp_matrix, sep="\t", index_col=0)

# Load metadata
metadata = pd.read_csv(args.metadata)
metadata = metadata.set_index("Sample_ID")

# Drop samples with missing County or Year
# Ensure sample IDs are unique
metadata = metadata.dropna(subset=["County", "Year"])
metadata = metadata[~metadata.index.duplicated(keep="first")]

# Make sure sample order matches
samples = snp_matrix.index.intersection(metadata.index)
snp_matrix = snp_matrix.loc[samples, samples]
metadata = metadata.loc[samples]

# === EXAMPLE 1: Geographic Distance ===
# Create a dummy distance matrix for counties
from sklearn.preprocessing import LabelEncoder
region_codes = LabelEncoder().fit_transform(metadata["County"])
geo_matrix = np.abs(region_codes[:, None] - region_codes[None, :])
samples = metadata.index.tolist()
geo_dm = DistanceMatrix(geo_matrix, ids=samples)

# === EXAMPLE 2: Temporal Distance ===
year_matrix = np.abs(metadata["Year"].values[:, None] - metadata["Year"].values[None, :])
year_dm = DistanceMatrix(year_matrix, ids=samples)

# === SNP Distance Matrix ===
snp_dm = DistanceMatrix(snp_matrix.values, ids=snp_matrix.index)

# === Run Mantel tests ===
r_geo, p_geo, _ = mantel(snp_dm, geo_dm, method='pearson', permutations=999)
r_year, p_year, _ = mantel(snp_dm, year_dm, method='pearson', permutations=999)

 # Save results to table
results_df = pd.DataFrame({
    'Distance Type': ['Geographic', 'Temporal'],
    'Mantel r': [r_geo, r_year],
    'Mantel r²': [r_geo**2, r_year**2],
    'p-value': [p_geo, p_year]
})
results_df.to_csv(f"{args.output_prefix}_mantel_results.tsv", sep="\t", index=False)

# Plot Mantel results
import matplotlib.pyplot as plt
import seaborn as sns
sns.set(style="whitegrid", context="talk")
fig, ax = plt.subplots(figsize=(6, 5))
ax.bar(results_df['Distance Type'], results_df['Mantel r'],
       color=["#66c2a5", "#fc8d62"], edgecolor='black', width=0.6)
ax.axhline(0, color='gray', linestyle='--', linewidth=0.8)
ax.set_ylabel("Mantel Correlation (r)", fontsize=14)
ax.set_ylim(0, 1)
ax.tick_params(labelsize=12)
ax.set_title("Mantel Test Results", fontsize=16)
for i, (r, p) in enumerate(zip(results_df['Mantel r'], results_df['p-value'])):
    sig = "*" if p < 0.05 else ""
    ax.text(i, r + 0.02, f"{r:.2f}{sig}\n(p={p:.3f})", ha='center', va='bottom', fontsize=10)
plt.tight_layout()
plt.savefig(f"{args.output_prefix}_mantel_barplot.tiff", dpi=300)