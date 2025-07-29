import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import argparse

def plot_snp_matrix(input_file, output_file):
    df = pd.read_csv(input_file, sep="\t", index_col=0)
    plt.figure(figsize=(10, 8))
    sns.heatmap(df, cmap="mako", linewidths=0.5, annot=True, fmt="d", cbar_kws={"label": "SNP Distance"})
    plt.title("Pairwise SNP Distance Matrix")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, format='tiff')
    return

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot SNP matrix heatmap")
    parser.add_argument("-i", "--input", required=True, help="Path to SNP matrix TSV file")
    parser.add_argument("-o", "--output", default="snp_matrix_heatmap.tiff", help="Output TIFF image")
    args = parser.parse_args()
    plot_snp_matrix(args.input, args.output)