import os
import pandas as pd
import matplotlib.pyplot as plt

def preprocess_file(filename):
    cleaned_data = []
    operon_id = None
    header_skipped = False

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()

            # Skip the header line
            if not header_skipped:
                header_skipped = True
                continue

            if line.isdigit():
                operon_id = line
            elif line:
                parts = line.split("\t")
                if len(parts) >= 7:
                    cleaned_data.append([operon_id] + parts[:7])
                else:
                    cleaned_data.append([operon_id] + parts + [''] * (7 - len(parts)))

    return pd.DataFrame(cleaned_data, columns=["Operon", "IdGene", "Type", "COGgene", "PosLeft", "postRight", "Strand", "Function"])

def main():
    filename = input("Enter path to operon .tsv file: ").strip()
    if not os.path.isfile(filename):
        print(f"❌ File not found: {filename}")
        return

    df = preprocess_file(filename)
    print(f"✅ Loaded {len(df)} rows from file.")

    df["PosLeft"] = pd.to_numeric(df["PosLeft"], errors="coerce")
    df["postRight"] = pd.to_numeric(df["postRight"], errors="coerce")
    df = df.dropna(subset=["PosLeft", "postRight"])

    df.to_csv("cleaned_operons.csv", index=False)
    print("📝 Cleaned data saved to 'cleaned_operons.csv'")

    os.makedirs("operon_plots", exist_ok=True)

    print("📊 Generating plots...")
    for operon_id, group in df.groupby("Operon"):
        fig, ax = plt.subplots(figsize=(10, 2))
        y = 0.5

        for _, row in group.iterrows():
            start, end = int(row["PosLeft"]), int(row["postRight"])
            gene = str(row["IdGene"])
            strand = str(row["Strand"]).strip()
            arrow = "->" if strand == "+" else "<-"

            ax.annotate("",
                        xy=(end, y), xytext=(start, y),
                        arrowprops=dict(arrowstyle=arrow, linewidth=2, color="blue"))
            ax.text((start + end) / 2, y + 0.1, gene, ha="center", fontsize=8)

        ax.set_xlim(group["PosLeft"].min() - 200, group["postRight"].max() + 200)
        ax.set_ylim(0, 1)
        ax.axis("off")
        ax.set_title(f"Operon {operon_id}")
        plt.tight_layout()
        plt.savefig(f"operon_plots/{operon_id}.png")
        plt.close()

    print("✅ All plots generated.")
    print("✅ Plots saved in 'operon_plots/'.")

if __name__ == "__main__":
    main()