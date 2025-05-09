#!/bin/bash

# Prompt for the input directory containing reads/contigs
read -e -p "Enter the input directory containing the reads or contigs: " input_dir

# Prompt for number of threads to use, showing available threads
if command -v nproc &> /dev/null; then
    available_threads=$(nproc)
else
    available_threads=$(sysctl -n hw.ncpu)
fi
echo "Available threads: $available_threads"
echo "Select thread usage mode:"
echo "1) Use all available threads ($available_threads)"
echo "2) Use all but one ($(($available_threads - 1)))"
echo "3) Use half of available threads ($(($available_threads / 2)))"
echo "4) Enter manually"
read -p "Choose an option [default: 1]: " thread_mode
thread_mode=${thread_mode:-1}

case $thread_mode in
    1) threads=$available_threads ;;
    2) threads=$(($available_threads - 1)) ;;
    3) threads=$(($available_threads / 2)) ;;
    4) read -p "Enter the number of threads to use: " threads ;;
    *) echo "Invalid option. Using all available threads."; threads=$available_threads ;;
esac

# Check if the input directory exists
if [[ ! -d "$input_dir" ]]; then
    echo "Input directory '$input_dir' does not exist. Exiting."
    exit 1
fi

# Prompt for the Kraken2 database path
read -e -p "Enter the full path to the Kraken2 database: " db
# Ask if the user wants to enable quick ID mode
read -p "Enable quick ID mode for faster but less sensitive classification? (y/n): " quick_mode
if [[ "$quick_mode" == "y" || "$quick_mode" == "Y" ]]; then
    kraken_opts="--quick"
    echo "Quick ID mode enabled."
else
    kraken_opts=""
fi

if [[ ! -d "$db" ]]; then
    echo "Database path '$db' does not exist. Exiting."
    exit 1
fi

# Prompt for the type of input (paired-end, single-end, or contigs)
echo "Select the type of input data:"
select read_type in "paired_end" "single_end" "contigs"; do
    case $read_type in
        paired_end)
            echo "You selected paired-end reads"
            break
            ;;
        single_end)
            echo "You selected single-end reads"
            break
            ;;
        contigs)
            echo "You selected contigs"
            break
            ;;
        *)
            echo "Invalid selection. Please choose a valid read type."
            ;;
    esac
done

# Create the output directory for Kraken2 results
mkdir -p taxid

# Navigate to the input directory
cd "$input_dir" || exit 1
mkdir reports
mkdir outputs

# Handle paired-end reads
if [[ "$read_type" == "paired_end" ]]; then
    # Check for paired FASTQ files
    if ! ls *R1_001.fastq.gz &>/dev/null; then
        echo "No matching FASTQ files (*R1_001.fastq.gz) found in '$input_dir'. Exiting."
        exit 1
    fi

    # Process each Read1 file
    for f in *R1_001.fastq.gz; do
        # Define Read1 and Read2
        RD1="$f"
        RD2="${f%_R1_001.fastq.gz}_R2_001.fastq.gz"

        # Log the file pairs
        echo ""
        echo "Processing paired-end sample: ${f%_R1_001.fastq.gz}"
        echo "Read1: $RD1"
        echo "Read2: $RD2"
        echo ""

        # Check if both Read1 and Read2 exist
        if [[ ! -f "$RD1" || ! -f "$RD2" ]]; then
            echo "Error: Missing pair for $RD1 and $RD2. Skipping."
            continue
        fi

        # Run Kraken2 for paired-end taxonomic identification
        echo "Running Kraken2 for paired-end sample ${f%_R1_001.fastq.gz} using the $db database..."
        kraken2 --db "$db" $kraken_opts --memory-mapping --gzip-compressed --minimum-base-quality 20 --paired --use-names --threads $threads --output outputs/${f%_R1_001.fastq.gz}_output.tsv --report reports/${f%_R1_001.fastq.gz}_report.tsv "$RD1" "$RD2"

        # Move the results to the 'taxid' folder
        mv outputs/${f%_R1_001.fastq.gz}_output.tsv ../taxid/
        mv reports/${f%_R1_001.fastq.gz}_report.tsv ../taxid/

        echo ""
        echo "Sample $(basename "$f" | sed 's/_R1_001.fastq.gz//') Kraken2 taxonomic identification complete."
        echo ""
    done

# Handle single-end reads
elif [[ "$read_type" == "single_end" ]]; then
    # Check for single-end FASTQ files
    if ! ls *.fastq.gz &>/dev/null; then
        echo "No matching FASTQ files (*.fastq.gz) found in '$input_dir'. Exiting."
        exit 1
    fi

    # Process each single-end FASTQ file
    for f in *.fastq.gz; do
        # Log the file
        echo ""
        echo "Processing single-end sample: ${f%.fastq.gz}"
        echo "Read: $f"
        echo ""

        # Run Kraken2 for single-end taxonomic identification
        echo "Running Kraken2 for single-end sample ${f%.fastq.gz} using the $db database..."
        kraken2 --db "$db" $kraken_opts --memory-mapping --gzip-compressed --minimum-base-quality 10 --use-names --threads $threads --output outputs/${f%.fastq.gz}_output.tsv --report reports/${f%.fastq.gz}_report.tsv "$f"

        # Move the results to the 'taxid' folder
        mv outputs/${f%.fastq.gz}_output.tsv ../taxid/
        mv reports/${f%.fastq.gz}_report.tsv ../taxid/

        echo ""
        echo "Sample ${f%.fastq.gz} Kraken2 taxonomic identification complete."
        echo ""
    done

# Handle contig files
elif [[ "$read_type" == "contigs" ]]; then
    # Check for contig files (assumes they are in FASTA format)
    if ! ls *.fasta &>/dev/null; then
        echo "No matching contig files (*.fasta) found in '$input_dir'. Exiting."
        exit 1
    fi

    # Process each contig file
    for f in *.fasta; do
        # Log the file
        echo ""
        echo "Processing contig sample: ${f%.fasta}"
        echo "Contig file: $f"
        echo ""

        # Run Kraken2 for contig taxonomic identification
        echo "Running Kraken2 for contig sample ${f%.fasta} using the $db database..."
        kraken2 --db "$db" $kraken_opts --use-names --memory-mapping --threads $threads --output outputs/${f%.fasta}_output.tsv --report reports/${f%.fasta}_report.tsv  "$f"

        # Move the results to the 'taxid' folder
        mv outputs/${f%.fasta}_output.tsv ../taxid/
        mv reports/${f%.fasta}_report.tsv ../taxid/

        echo ""
        echo "Sample ${f%.fasta} Kraken2 taxonomic identification complete."
        echo ""
    done
fi

# Navigate back to the original directory
cd - >/dev/null || exit 1

echo "All samples processed. Taxonomic results are saved in the 'reports' and 'outputs' directories."