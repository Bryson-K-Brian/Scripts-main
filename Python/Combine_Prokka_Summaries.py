

import os
import pandas as pd
import argparse

def parse_prokka_summary(summary_file):
    print(f"Parsing {summary_file}")
    sample_name = os.path.basename(os.path.dirname(summary_file))
    data = {"Sample": sample_name}

    with open(summary_file) as f:
        for line in f:
            parts = line.strip().split(":")
            if len(parts) == 2:
                key, value = parts
                data[key.strip()] = value.strip()

    return data

def combine_prokka_summaries(input_dir, output_excel):
    records = []

    for root, dirs, files in os.walk(input_dir):
        for file in files:
            if file.endswith(".txt"):
                file_path = os.path.join(root, file)
                record = parse_prokka_summary(file_path)
                records.append(record)

    if not records:
        print("No Prokka summaries were found.")
        return

    df = pd.DataFrame(records)
    df = df.sort_values(by="Sample")
    df.to_excel(output_excel, index=False)
    print(f"Combined Prokka summary saved to: {output_excel}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine Prokka summary outputs into an Excel sheet.")
    parser.add_argument("-i", "--input", required=True, help="Parent directory with Prokka result folders")
    parser.add_argument("-o", "--output", required=True, help="Output Excel file name")
    args = parser.parse_args()

    combine_prokka_summaries(args.input, args.output)