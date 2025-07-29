import argparse
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def summarize_qc(input_csv, output_prefix="genome_qc_summary"):
    df = pd.read_csv(input_csv)
    df.columns = df.columns.str.strip()  # remove leading/trailing whitespace
    df.rename(columns=lambda x: x.strip(), inplace=True)

    # Define numeric QC and BUSCO columns
    numeric_cols = [
        "N50", "L50", "GC (%)", "Largest contig", "Ref Genome length (%)",
        "Contigs", "bases", "Complete (%)", "Fragmented (%)", "Missing (%)"
    ]
    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # === Summary Tables ===
    df.to_csv(f"{output_prefix}_cleaned_data.csv", index=False)
    df[numeric_cols].describe().T.to_csv(f"{output_prefix}_overall.tsv", sep="\t")
    df.groupby("County")[numeric_cols].agg(["mean", "median"]).to_csv(f"{output_prefix}_by_county.tsv", sep="\t")
    if "Year" in df.columns:
        df.groupby("Year")[numeric_cols].agg(["mean", "median"]).to_csv(f"{output_prefix}_by_year.tsv", sep="\t")

    sns.set_theme(style="whitegrid")

    # === BUSCO Stacked Barplot ===
    busco_cols = ["Complete (%)", "Fragmented (%)", "Missing (%)"]
    if "Sample_ID" in df.columns:
        df_busco = df[["Sample_ID"] + busco_cols].set_index("Sample_ID")
        df_busco.plot(kind="bar", stacked=True, figsize=(12, 6), colormap="Set2")
        plt.ylabel("BUSCO Counts")
        plt.title("BUSCO Completeness per Sample")
        plt.tight_layout()
        plt.savefig(f"{output_prefix}_busco_stacked_barplot.png", dpi=300)
        plt.close()

    # === Specialty Gene Heatmap ===
    gene_cols = [col for col in df.columns if any(tag in col.lower() for tag in ["amr", "vf", "res"])]
    if gene_cols:
        gene_df = df.set_index("Sample_ID")[gene_cols].fillna(0).astype(float)
        plt.figure(figsize=(12, 10))
        sns.heatmap(gene_df, cmap="viridis", cbar_kws={'label': 'Presence (1) / Absence (0)'})
        plt.title("Heatmap of Specialty Genes")
        plt.tight_layout()
        plt.savefig(f"{output_prefix}_specialty_genes_heatmap.png", dpi=300)
        plt.close()

    # === CDS, rRNA, tRNA Barplots ===
    for gene_feature in ["CDS", "rRNA", "tRNA"]:
        if gene_feature in df.columns:
            plt.figure(figsize=(12, 6))
            sns.barplot(x="Sample_ID", y=gene_feature, data=df)
            plt.title(f"{gene_feature} Counts per Sample")
            plt.xticks(rotation=90)
            plt.tight_layout()
            plt.savefig(f"{output_prefix}_{gene_feature.lower()}_barplot.tiff", dpi=300)
            plt.close()

    print(f"✅ Summary outputs saved with prefix '{output_prefix}'")

# === CLI Support ===
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Summarize genome assembly QC, BUSCO completeness, and specialty genes.")
    parser.add_argument("--input", required=True, help="Path to cleaned Cholera_Analysis_Results.csv")
    parser.add_argument("--output_prefix", default="genome_qc_summary", help="Prefix for output files")
    args = parser.parse_args()

    summarize_qc(args.input, args.output_prefix)