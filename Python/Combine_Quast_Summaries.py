import os
import pandas as pd
import argparse
import re

def parse_quast_report(report_file):
    print(f"Parsing {report_file}")
    sample_name = os.path.basename(os.path.dirname(report_file))
    data = {"Sample": sample_name}

    with open(report_file) as f:
        lines = f.readlines()

    parsing = False
    for line in lines:
        if not parsing:
            if line.strip().startswith("Assembly"):
                parsing = True
        elif line.strip() == "":
            continue
        else:
            parts = re.split(r'\s{2,}', line.strip())
            if len(parts) == 2:
                key, value = parts
                data[key] = value

    return data

def combine_quast_reports(input_dir, output_excel):
    records = []

    for root, dirs, files in os.walk(input_dir):
        for file in files:
            if file == "report.txt":
                file_path = os.path.join(root, file)
                record = parse_quast_report(file_path)
                records.append(record)

    if not records:
        print("No QUAST reports were found.")
        return

    df = pd.DataFrame(records)
    df = df.sort_values(by="Sample")

    # Select only the desired columns if they exist
    desired_columns = ["Sample", "L50", "N50", "GC (%)", "Largest contig", "Genome fraction (%)"]
    df = df[[col for col in desired_columns if col in df.columns]]

    df.to_excel(output_excel, index=False)
    print(f"Combined QUAST summary saved to: {output_excel}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine QUAST report.txt outputs into an Excel sheet.")
    parser.add_argument("-i", "--input", required=True, help="Parent directory with QUAST result folders")
    parser.add_argument("-o", "--output", required=True, help="Output Excel file name")
    args = parser.parse_args()

    combine_quast_reports(args.input, args.output)
