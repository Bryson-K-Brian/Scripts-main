import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
import argparse

def plot_pca(input_file, metadata_file, output_file, color_by):
    df = pd.read_csv(input_file, sep="\t", index_col=0)
    metadata = pd.read_csv(metadata_file)
    metadata = metadata.dropna(subset=["Sample_ID"])
    metadata = metadata.set_index("Sample_ID", drop=False).drop_duplicates(subset="Sample_ID")
    # Align SNP matrix and metadata
    metadata = metadata.loc[metadata.index.intersection(df.index)]
    df = df.loc[metadata.index, metadata.index]

    # Drop samples with any NaN values in the SNP matrix or metadata
    nan_samples_df = df[df.isna().any(axis=1)].index.union(df.columns[df.isna().any()])
    nan_samples_meta = metadata[metadata.isna().any(axis=1)].index
    nan_samples = nan_samples_df.union(nan_samples_meta)
    df = df.drop(index=nan_samples, columns=nan_samples)
    metadata = metadata.drop(index=nan_samples)

    pca = PCA(n_components=2)
    components = pca.fit_transform(df)

    # Ensure metadata and PCA coordinates are aligned
    metadata = metadata.loc[df.index]

    plt.figure(figsize=(10, 8))
    groups = sorted(metadata[color_by].dropna().unique())
    colors = plt.get_cmap("tab20", len(groups))

    from matplotlib.patches import Ellipse
    import numpy as np

    for i, group in enumerate(groups):
        subset = metadata[metadata[color_by] == group]
        coords = components[metadata.index.get_indexer(subset.index)]
        plt.scatter(coords[:, 0], coords[:, 1], label=group, color=colors(i), s=50)
        if len(coords) > 2:
            cov = np.cov(coords, rowvar=False)
            mean = coords.mean(axis=0)
            vals, vecs = np.linalg.eigh(cov)
            order = vals.argsort()[::-1]
            vals = vals[order]
            vecs = vecs[:, order]
            angle = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
            # 95% confidence interval (2 std devs)
            width, height = 2 * 2 * np.sqrt(vals)
            ellipse = Ellipse(xy=mean, width=width, height=height, angle=angle,
                              color=colors(i), alpha=0.1, linewidth=1.5, zorder=0, label=f"{group} (ellipse)")
            plt.gca().add_patch(ellipse)
            # Removed convex hull overlay to keep only ellipses

    plt.title(f"PCA of V cholerae genomic SNP Distances (colored by {color_by})")
    explained_var = pca.explained_variance_ratio_ * 100
    plt.xlabel(f"PC1 ({explained_var[0]:.1f}%)")
    plt.ylabel(f"PC2 ({explained_var[1]:.1f}%)")
    plt.legend(title=color_by, bbox_to_anchor=(1.05, 1), loc='upper left', frameon=True)
    plt.tight_layout(rect=[0, 0, 0.85, 1])  # adjust layout to accommodate legend
    plt.savefig(output_file, dpi=300, format='tiff')
    plt.savefig(output_file.replace('.tiff', '.png'), dpi=300, format='png')
    coords_df = pd.DataFrame(components, index=metadata.index, columns=["PC1", "PC2"])
    coords_df[color_by] = metadata[color_by].values
    coords_df.to_csv("pca_coordinates.tsv", sep="\t")
    print(f"✅ PCA plot saved to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="PCA of SNP distance matrix with County coloring")
    parser.add_argument("-i", "--input", required=True, help="SNP matrix TSV")
    parser.add_argument("-m", "--metadata", required=True, help="Sample metadata CSV with County column")
    parser.add_argument("-o", "--output", default="snp_pca_by_County.tiff", help="Output PCA TIFF file")
    parser.add_argument("--color_by", default="Year", help="Metadata column to color by (e.g. Year or County)")
    args = parser.parse_args()
    plot_pca(args.input, args.metadata, args.output, args.color_by)