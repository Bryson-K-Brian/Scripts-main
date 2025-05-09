import os
import pandas as pd
import argparse

def parse_mlst_line(line, headers):
    parts = line.strip().split(',')
    if len(parts) < len(headers):
        return None
    data = {headers[i]: parts[i] for i in range(len(headers))}
    data['Sample'] = os.path.basename(data['FILE']).replace('.fasta', '').replace('.fa', '').replace('.txt', '').replace('.tsv', '')
    data.pop('FILE', None)
    return data

def combine_mlst_results(input_dir, output_excel):
    rows = []
    
    for root, _, files in os.walk(input_dir):
        for fname in files:
            if fname.endswith('.csv') or fname.endswith('.tsv') or fname.endswith('.txt'):
                with open(os.path.join(root, fname)) as f:
                    lines = [line for line in f if line.strip() and not line.startswith('#')]
                    if not lines:
                        continue
                    headers = lines[0].strip().split(',')
                    for line in lines[1:]:
                        if ',' not in line:
                            continue
                        parsed = parse_mlst_line(line, headers)
                        if parsed:
                            rows.append(parsed)
    
    if not rows:
        print("No valid MLST data found.")
        return

    df = pd.DataFrame(rows)
    df = df.sort_values(by='Sample')
    df.to_excel(output_excel, index=False)
    print(f"MLST results combined into: {output_excel}")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Combine MLST results into an Excel sheet.')
    parser.add_argument('-i', '--input', required=True, help='Directory with MLST result files')
    parser.add_argument('-o', '--output', required=True, help='Output Excel file name')
    args = parser.parse_args()

    combine_mlst_results(args.input, args.output)