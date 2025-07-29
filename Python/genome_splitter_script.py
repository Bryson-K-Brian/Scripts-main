from Bio import SeqIO
from collections import defaultdict
import os
import readline
import glob
import re
import csv

# Function for tab completion
def complete(text, state):
    return (glob.glob(text+'*')+[None])[state]

readline.set_completer(complete)
readline.parse_and_bind("tab: complete")

# Ask for input file
input_file = input("Enter the path to the input FASTA file: ")
while not os.path.isfile(input_file):
    print("File not found. Please enter a valid path.")
    input_file = input("Enter the path to the input FASTA file: ")

# Ask for metadata file
metadata_file = input("Enter the path to the metadata CSV file: ")
while not os.path.isfile(metadata_file):
    print("File not found. Please enter a valid path.")
    metadata_file = input("Enter the path to the metadata CSV file: ")

# Read metadata into a dictionary
metadata = {}
with open(metadata_file, newline='') as csvfile:
    reader = csv.DictReader(csvfile)
    for row in reader:
        # Use 'Genome ID' as the key and extract relevant metadata
        genome_id = row['Genome ID'].strip().lower()
        metadata[genome_id] = {
            'Country': row.get('Isolation Country', 'Unknown'),
            'CollectionDate': row.get('Collection Date', 'Unknown'),
            'Genome Name': row.get('Genome Name', 'Unknown'),
            'Strain': row.get('Strain', 'Unknown'),
            'Isolation Country': row.get('Isolation Country', 'Unknown'),
            'Collection Year': row.get('Collection Year', 'Unknown')
        }

output_dir = "output/"

# Ensure output directory exists
os.makedirs(output_dir, exist_ok=True)

# Dictionary to hold sequences by genome
genomes = defaultdict(list)

# Parse the FASTA file
for record in SeqIO.parse(input_file, "fasta"):
    # Extract genome ID from the second part (index 1) inside brackets, split by pipe symbol
    if "[" in record.description:
        bracket_content = record.description.split("[")[1].split("]")[0]
        genome_id = bracket_content.split("|")[1].strip().lower()
    else:
        genome_id = "unknown"
    
    # Sanitize genome ID to be filesystem safe
    sanitized_genome_id = re.sub(r'[^a-zA-Z0-9._-]', '_', genome_id)
    
    genomes[sanitized_genome_id].append(record)

# Write each genome's sequences to a separate FASTA file
for genome_id, records in genomes.items():
    # Extract metadata fields for filename
    meta = metadata.get(genome_id, {})
    name = meta.get('Genome Name', 'Unknown').replace(' ', '_') if 'Genome Name' in meta else 'Unknown'
    strain = meta.get('Strain', 'Unknown').replace(' ', '_') if 'Strain' in meta else 'Unknown'
    isolation_country = meta.get('Isolation Country', 'Unknown').replace(' ', '_')
    isolation_year = meta.get('Collection Year', 'Unknown')  # Use 'Collection Year' field if exists

    # Sanitize filename components
    def sanitize(s):
        return re.sub(r'[^a-zA-Z0-9._-]', '_', s)

    filename_parts = [
        sanitize(name),
        sanitize(strain),
        sanitize(isolation_country),
        sanitize(isolation_year)
    ]

    filename = "_".join(filename_parts) + ".fasta"
    output_file = os.path.join(output_dir, filename)
    
    country = metadata.get(genome_id, {}).get('Country', 'Unknown')
    collection_date = metadata.get(genome_id, {}).get('CollectionDate', 'Unknown')

    # Add metadata to sequence descriptions
    for record in records:
        record.description += f" | Country: {country} | Collection Date: {collection_date}"
        record.id = record.id  # Keep the original ID
        record.name = record.name  # Keep the original name
    
    # Ensure the directory exists before writing the file
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    
    with open(output_file, "w") as f:
        SeqIO.write(records, f, "fasta")

print(f"Processing complete. Separated genomes are saved in '{output_dir}'")
