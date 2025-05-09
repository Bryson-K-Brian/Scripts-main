import os
import pandas as pd
import argparse

def combine_csv_files_to_excel(input_dir, output_excel):
    combined = []

    for fname in os.listdir(input_dir):
        if fname.endswith('.csv'):
            path = os.path.join(input_dir, fname)
            try:
                df = pd.read_csv(path)
                sample_name = os.path.splitext(fname)[0]
                df['Sample'] = sample_name
                combined.append(df)
            except Exception as e:
                print(f"Skipping {fname} due to error: {e}")

    if combined:
        result = pd.concat(combined, ignore_index=True)
        result.to_excel(output_excel, index=False)
        print(f"Combined Excel file saved to: {output_excel}")
    else:
        print("No CSV files found or all files failed to read.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine CSV files and save as Excel with filename column.")
    parser.add_argument("-i", "--input", required=True, help="Directory containing CSV files")
    parser.add_argument("-o", "--output", required=True, help="Output Excel file")
    args = parser.parse_args()

    combine_csv_files_to_excel(args.input, args.output)