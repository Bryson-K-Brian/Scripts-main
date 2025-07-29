#!/bin/bash

# Function to relabel one fasta file
relabel_fasta() {
    local input="$1"
    local basename=$(basename "$input")
    local prefix="${basename%%.*}"
    local output="${input%.*}_relabeled.fasta"
    
    local count=1
    echo "Processing $input → $output"
    
    while IFS= read -r line; do
        if [[ "$line" == ">"* ]]; then
            echo ">${prefix}_${count}"
            ((count++))
        else
            echo "$line"
        fi
    done < "$input" > "$output"
}

# Main logic
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 file1.fasta [file2.fasta ...] or $0 /path/to/directory"
    exit 1
fi

# Handle directory or files
if [[ -d "$1" ]]; then
    for file in "$1"/*.{fasta,fa,fna}; do
        [[ -f "$file" ]] && relabel_fasta "$file"
    done
else
    for file in "$@"; do
        [[ -f "$file" ]] && relabel_fasta "$file"
    done
fi