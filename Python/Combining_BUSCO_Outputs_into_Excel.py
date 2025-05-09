import os
import glob
import pandas as pd
import argparse
import re

def extract_sample_name(file_name):
    # Example: short_summary.specific.vibrionales_odb10.260-23_S1.txt
    # Split by '.', then re-join from 3rd index onward (i.e., after the lineage)
    parts = file_name.split('.')
    if len(parts) >= 4:
        return '.'.join(parts[3:]).replace('.txt', '')
    return file_name.replace('.txt', '')

def parse_busco_summary(summary_file):
    print(f"Parsing {summary_file}")
    sample_name = extract_sample_name(os.path.basename(summary_file))
    data = {"Sample": sample_name}

    with open(summary_file) as f:
        for line in f:
            # Extracting the BUSCO summary percentages
            if "C:" in line and "S:" in line and "D:" in line and "F:" in line:
                match = re.search(r"C:(\d+\.?\d*)%.*?S:(\d+\.?\d*)%.*?D:(\d+\.?\d*)%.*?F:(\d+\.?\d*)%.*?M:(\d+\.?\d*)%", line)
                if match:
                    data["Complete (%)"] = float(match.group(1))
                    data["Single (%)"] = float(match.group(2))
                    data["Duplicated (%)"] = float(match.group(3))
                    data["Fragmented (%)"] = float(match.group(4))
                    data["Missing (%)"] = float(match.group(5))
            # Extracting missing BUSCO count
            if "Missing" in line:
                match = re.search(r"Missing:\s+(\d+)", line)
                if match:
                    data["Missing (n)"] = int(match.group(1))
            # Extracting the total number of BUSCOs
            elif line.startswith("Total BUSCO groups"):
                match = re.search(r"Total BUSCO groups:\s+(\d+)", line)
                if match:
                    data["Total BUSCOs"] = int(match.group(1))
    return data

def combine_busco_summaries(input_dir, output_excel):
    records = []

    for root, dirs, files in os.walk(input_dir):
        for file in files:
            if file.startswith("short_summary.") and file.endswith(".txt"):
                file_path = os.path.join(root, file)
                record = parse_busco_summary(file_path)
                records.append(record)

    if not records:
        print("No BUSCO summaries were found.")
        return

    df = pd.DataFrame(records)
    df = df.sort_values(by="Sample")
    df.to_excel(output_excel, index=False)
    print(f"Combined BUSCO summary saved to: {output_excel}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine BUSCO summaries from files into an Excel sheet.")
    parser.add_argument("-i", "--input", required=True, help="Parent directory with BUSCO results")
    parser.add_argument("-o", "--output", required=True, help="Output Excel file name (e.g., busco_summary.xlsx)")
    args = parser.parse_args()

    combine_busco_summaries(args.input, args.output)