import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from pathlib import Path
import argparse

def load_abricate_file(file_path):
    """Load ABRicate TSV/CSV file and return a DataFrame with sample and gene presence"""
    if file_path.suffix == ".tsv":
        df = pd.read_csv(file_path, sep="\t", comment="#")
    elif file_path.suffix == ".csv":
        df = pd.read_csv(file_path, header=0)
        print(f"🔍 Loaded data from {file_path.name}:\n", df.head())

    if df.empty:
        return pd.DataFrame()

    # Dynamically choose a column to represent the gene
    for col in ["GENE", "SEQUENCE", "PRODUCT", "ACCESSION", "ID"]:        
        if col in df.columns:
            df["GENE"] = df[col]
            break
    else:
        print(f"Available columns in {file_path.name}:", df.columns.tolist())
        raise ValueError(f"❌ No valid gene column found in {file_path.name}")

    df["sample"] = file_path.stem.replace("_vfdb", "").replace("-vfdb", "")
    return df[["sample", "GENE"]]

def make_presence_matrix(file_list):
    """Build a presence/absence matrix from multiple ABRicate files"""
    matrix = pd.DataFrame()

    for file in file_list:
        df = load_abricate_file(file)
        if df.empty:
            continue
        df["presence"] = 1
        matrix = pd.concat([matrix, df])

    pivot = matrix.pivot_table(index="GENE", columns="sample", values="presence", fill_value=0)
    return pivot

def plot_heatmap(presence_matrix, output="abricate_heatmap.tiff"):
    """Plot clustered gene presence/absence heatmap with binary color legend"""
    import matplotlib.colors as mcolors
    palette = mcolors.ListedColormap(["white", "black"])
    
    g = sns.clustermap(
        presence_matrix,
        cmap="viridis",
        row_cluster=False,
        linewidths=0.2,
        figsize=(14, 10)
    )
    g.ax_heatmap.set_xlabel("Samples")
    g.ax_heatmap.set_ylabel("Genes")
    g.savefig(output, dpi=300, format="tiff", bbox_inches='tight')
    print(f"✅ Heatmap saved to {output}")

def main():
    parser = argparse.ArgumentParser(description="Generate ABRicate presence/absence heatmap")
    parser.add_argument("-i", "--input_dir", required=True, help="Directory with ABricate TSV files")
    parser.add_argument("-o", "--output", default="abricate_heatmap.tiff", help="Output heatmap image filename")
    args = parser.parse_args()

    files = list(Path(args.input_dir).glob("*.tsv")) + list(Path(args.input_dir).glob("*.csv"))
    if not files:
        print("❌ No TSV files found in the input directory.")
        return

    presence_matrix = make_presence_matrix(files)
    plot_heatmap(presence_matrix, args.output)

if __name__ == "__main__":
    main()