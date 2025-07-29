import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
import argparse

def plot_pca(input_file, metadata_file, output_file):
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
    Counties = metadata["County"].unique()
    colors = plt.get_cmap("tab20", len(Counties))

    for i, County in enumerate(Counties):
        subset = metadata[metadata["County"] == County]
        coords = components[metadata.index.get_indexer(subset.index)]
        plt.scatter(coords[:, 0], coords[:, 1], label=County, color=colors(i), s=50)

    plt.title("PCA of V cholerae genomic SNP Distances (colored by County)")
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.legend(title="County", bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, format='tiff')
    print(f"✅ PCA plot saved to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="PCA of SNP distance matrix with County coloring")
    parser.add_argument("-i", "--input", required=True, help="SNP matrix TSV")
    parser.add_argument("-m", "--metadata", required=True, help="Sample metadata CSV with County column")
    parser.add_argument("-o", "--output", default="snp_pca_by_County.tiff", help="Output PCA TIFF file")
    args = parser.parse_args()
    plot_pca(args.input, args.metadata, args.output)