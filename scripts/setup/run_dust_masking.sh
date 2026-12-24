#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 INPUT_FASTA OUTPUT_FASTA"
    exit 1
fi

INPUT_FASTA="$1"
OUTPUT_FASTA="$2"

BLAST_BIN="${HOME}/.local/ncbi-blast-2.17.0+/bin"
export PATH="${BLAST_BIN}:${PATH}"

if ! command -v dustmasker >/dev/null 2>&1; then
    echo "ERROR: dustmasker not found. Run install_blast.sh first."
    exit 1
fi

if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "ERROR: Input FASTA not found: $INPUT_FASTA"
    exit 1
fi

if [[ "$INPUT_FASTA" -ef "$OUTPUT_FASTA" ]]; then
    echo "ERROR: Input and output must be different files."
    exit 1
fi

mkdir -p "$(dirname "$OUTPUT_FASTA")"

dustmasker \
    -in "$INPUT_FASTA" \
    -out "$OUTPUT_FASTA" \
    -infmt fasta \
    -outfmt fasta \
    -hard_masking \
    -window 64 \
    -level 20 \
    -linker 1

test -s "$OUTPUT_FASTA"

echo "DUST masking completed successfully."
echo "Original FASTA preserved."
