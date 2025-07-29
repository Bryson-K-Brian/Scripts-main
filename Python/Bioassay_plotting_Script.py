import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import os

def plot_bar_chart(row, output_dir, index):
    # Prepare values
    test_kd = row['Test_KD_60_min'] / row['Test_Mosquito_Number'] * 100 if row['Test_Mosquito_Number'] else 0
    test_mort = row['Test_Dead_24_Hrs'] / row['Test_Mosquito_Number'] * 100 if row['Test_Mosquito_Number'] else 0
    ctrl_kd = row['Control_KD_60_min'] / row['Control_Mosquito_Number'] * 100 if row['Control_Mosquito_Number'] else 0
    ctrl_mort = row['Control_Dead_24_Hrs'] / row['Control_Mosquito_Number'] * 100 if row['Control_Mosquito_Number'] else 0

    labels = ["Test KD (1hr)", "Test Mortality (24h)", "Control KD (1hr)", "Control Mortality (24h)"]
    values = [test_kd, test_mort, ctrl_kd, ctrl_mort]
    colors = ['tab:blue', 'tab:green', 'tab:orange', 'tab:orange']

    fig, ax = plt.subplots(figsize=(10, 6))
    bars = ax.bar(labels, values, color=colors)

    ax.set_ylim(0, 110)
    ax.set_ylabel("Percentage (%)")
    ax.set_title(f"{row['County']}, {row['Subcounty']}, {row['Village']} | {row['Collection_Stage']}", fontsize=10)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=10, ha='right')

    # Add threshold lines
    ax.axhline(80, color='gray', linestyle='--', linewidth=1, label='Mortality 80% Threshold')
    ax.axhline(95, color='black', linestyle='--', linewidth=1, label='KD 95% Threshold')
    ax.text(len(labels) - 0.4, 80 + 1, '80% Mortality Threshold', color='gray', fontsize=9, va='bottom')
    ax.text(len(labels) - 0.4, 95 + 1, '95% KD Threshold', color='black', fontsize=9, va='bottom')

    # Legend below, including threshold lines
    legend_labels = [
        f"Test KD (1hr): {row['Species']}",
        f"Test Mortality (24h): {row['Species']}",
        f"Control: {row['Control_Species']}"
    ]
    legend_colors = ['tab:blue', 'tab:green', 'tab:orange']
    handles = [plt.Rectangle((0,0),1,1, color=c) for c in legend_colors]
    ax.legend(handles=handles, labels=legend_labels, loc='lower center', bbox_to_anchor=(0.5, -0.35), ncol=3, fontsize=10)

    plt.tight_layout(rect=[0, 0, 1, 1])

    safe_loc = f"{row['County']}_{row['Subcounty']}_{row['Village']}".replace(" ", "_")
    filename = f"Chart_{index}_{safe_loc}"
    plt.savefig(os.path.join(output_dir, f"{filename}.tiff"), dpi=300)
    plt.savefig(os.path.join(output_dir, f"{filename}.svg"))
    plt.savefig(os.path.join(output_dir, f"{filename}.png"), dpi=300)
    plt.close()

def main(input_csv):
    output_dir = "bioassay_plots"
    os.makedirs(output_dir, exist_ok=True)

    df = pd.read_csv(input_csv)
    df.rename(columns=lambda x: x.strip().replace('\ufeff', ''), inplace=True)

    for i, row in df.iterrows():
        plot_bar_chart(row, output_dir, i)

    print(f"✅ Plots saved to: {output_dir}/")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate simplified bioassay bar plots.")
    parser.add_argument("input_csv", help="Path to CSV file")
    args = parser.parse_args()
    main(args.input_csv)