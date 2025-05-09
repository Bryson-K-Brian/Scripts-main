import pandas as pd
import argparse

def create_presence_absence(input_excel, output_excel, gene_col="GENE", min_identity=None, min_coverage=None):
    # Ensure output ends with .xlsx
    if not output_excel.endswith(".xlsx"):
        output_excel += ".xlsx"

    # Load all sheets from input Excel file
    all_sheets = pd.read_excel(input_excel, sheet_name=None)

    with pd.ExcelWriter(output_excel) as writer:
        for db_name, df in all_sheets.items():
            if not {"Sample", gene_col}.issubset(df.columns):
                print(f"Skipping sheet '{db_name}' — missing required columns.")
                continue
            
            # Apply identity filter if specified
            if min_identity is not None and "IDENTITY" in df.columns:
                df = df[df["IDENTITY"] >= min_identity]

            # Apply coverage filter if specified
            if min_coverage is not None and "COVERAGE" in df.columns:
                df = df[df["COVERAGE"] >= min_coverage]

            # If filtering results in an empty DataFrame, skip
            if df.empty:
                print(f"No data left in sheet '{db_name}' after filtering.")
                continue

            # Create binary presence/absence matrix
            matrix = df.pivot_table(
                index="Sample",
                columns=gene_col,
                aggfunc="size",
                fill_value=0
            )
            matrix[matrix > 0] = 1

            # Save to sheet named after the database (trimmed to 31 chars)
            matrix.to_excel(writer, sheet_name=db_name[:31])
    
    print(f"Presence/absence matrices saved to: {output_excel}")


# ----- Entry Point -----
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create presence/absence matrices from abricate Excel data.")
    parser.add_argument("-i", "--input", required=True, help="Combined Excel file from abricate")
    parser.add_argument("-o", "--output", required=True, help="Output Excel file for presence/absence matrices")
    parser.add_argument("-g", "--genecol", default="GENE", help="Column name for genes (default: GENE)")
    parser.add_argument("--min_identity", type=float, default=None, help="Minimum percent identity filter (e.g., 90)")
    parser.add_argument("--min_coverage", type=float, default=None, help="Minimum coverage filter (e.g., 80)")

    args = parser.parse_args()

    create_presence_absence(args.input, args.output, args.genecol, args.min_identity, args.min_coverage)