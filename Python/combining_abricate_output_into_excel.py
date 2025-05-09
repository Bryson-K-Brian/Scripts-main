import pandas as pd
import os
import glob
import argparse

def combine_abricate_csvs(input_dir, output_excel):
    # Find all CSV files
    csv_files = glob.glob(os.path.join(input_dir, "*.csv"))

    if not csv_files:
        print(f"No CSV files found in {input_dir}")
        return

    db_dict = {}

    for filepath in csv_files:
        filename = os.path.basename(filepath)

        try:
            # Expect format: sample_database.csv
            sample_name, db_name = os.path.splitext(filename)[0].rsplit("_", 1)

            df = pd.read_csv(filepath)
            df["Sample"] = sample_name
            df["Database"] = db_name

            if db_name not in db_dict:
                db_dict[db_name] = []
            db_dict[db_name].append(df)

        except Exception as e:
            print(f"Error processing {filename}: {e}")

    def sanitize_sheet_name(name, used_names):
        # Remove invalid Excel sheet name characters and truncate to 31 chars
        invalid_chars = r'[]:*?/\\'
        for ch in invalid_chars:
            name = name.replace(ch, "")
        name = name[:31]
        original_name = name
        count = 1
        while name in used_names:
            suffix = f"_{count}"
            name = (original_name[:31 - len(suffix)] + suffix) if len(original_name) + len(suffix) > 31 else original_name + suffix
            count += 1
        used_names.add(name)
        return name

    # Write to Excel with a sheet per database
    used_sheet_names = set()
    with pd.ExcelWriter(output_excel) as writer:
        for db_name, df_list in db_dict.items():
            combined_df = pd.concat(df_list, ignore_index=True)
            if combined_df.empty:
                continue
            sheet_name = sanitize_sheet_name(db_name, used_sheet_names)
            combined_df.to_excel(writer, sheet_name=sheet_name, index=False)

    print(f"Combined Excel file saved to: {output_excel}")

# --------- Entry Point ---------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine abricate CSV outputs into Excel with separate sheets per database.")
    parser.add_argument("-i", "--input", required=True, help="Path to folder containing abricate CSV files")
    parser.add_argument("-o", "--output", required=True, help="Output Excel file name (e.g., combined.xlsx)")

    args = parser.parse_args()

    combine_abricate_csvs(args.input, args.output)