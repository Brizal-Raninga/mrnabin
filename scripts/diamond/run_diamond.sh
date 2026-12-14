
#!/usr/bin/env bash

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash run_diamond.sh \
      --input-dir PROTEIN_FASTA_DIR \
      --database DIAMOND_DATABASE_PREFIX \
      --output-dir RESULTS_DIR \
      [--threads NUMBER] \
      [--diamond PATH]

Options:
  --input-dir    Directory containing protein FASTA files.
  --database     Path to the prebuilt DIAMOND database prefix.
  --output-dir   Directory for DIAMOND result files.
  --threads      Number of CPU threads (default: 4).
  --diamond      Path to DIAMOND executable (default: diamond).
  --help         Display this help message.

Supported input extensions:
  .faa, .pep, .fa, .fasta

Only files directly inside the input directory are processed.
The DIAMOND database must already exist.
This script does not download or build databases.
EOF
}

INPUT_DIR=""
DATABASE=""
OUTPUT_DIR=""
THREADS=4
DIAMOND="diamond"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input-dir)
            INPUT_DIR="${2:?Missing input directory}"
            shift 2
            ;;
        --database)
            DATABASE="${2:?Missing database prefix}"
            shift 2
            ;;
        --output-dir)
            OUTPUT_DIR="${2:?Missing output directory}"
            shift 2
            ;;
        --threads)
            THREADS="${2:?Missing thread count}"
            shift 2
            ;;
        --diamond)
            DIAMOND="${2:?Missing DIAMOND executable path}"
            shift 2
            ;;
        --help|-h)
            usage
            exit 0
            ;;
        *)
            echo "ERROR: Unknown option: $1" >&2
            usage
            exit 1
            ;;
    esac
done

if [[ -z "$INPUT_DIR" || -z "$DATABASE" || -z "$OUTPUT_DIR" ]]; then
    echo "ERROR: Input directory, database, and output directory are required." >&2
    usage
    exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "ERROR: Input directory does not exist: $INPUT_DIR" >&2
    exit 1
fi

if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: Threads must be a positive integer." >&2
    exit 1
fi

if [[ "$DIAMOND" == */* ]]; then
    if [[ ! -x "$DIAMOND" ]]; then
        echo "ERROR: DIAMOND executable not found or not executable: $DIAMOND" >&2
        exit 1
    fi
else
    if ! command -v "$DIAMOND" >/dev/null 2>&1; then
        echo "ERROR: DIAMOND executable not found in PATH: $DIAMOND" >&2
        echo "Install DIAMOND or provide its path using --diamond." >&2
        exit 1
    fi
fi

if [[ ! -f "${DATABASE}.dmnd" ]]; then
    echo "ERROR: DIAMOND database not found: ${DATABASE}.dmnd" >&2
    exit 1
fi

shopt -s nullglob

INPUT_FILES=(
    "$INPUT_DIR"/*.faa
    "$INPUT_DIR"/*.pep
    "$INPUT_DIR"/*.fa
    "$INPUT_DIR"/*.fasta
)

if [[ ${#INPUT_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No supported protein FASTA files found in $INPUT_DIR" >&2
    exit 1
fi

declare -A SEEN_DATASETS

for QUERY in "${INPUT_FILES[@]}"; do
    FILENAME=$(basename "$QUERY")
    DATASET="${FILENAME%.*}"

    if [[ -n "${SEEN_DATASETS[$DATASET]:-}" ]]; then
        echo "ERROR: Multiple input files would produce the same output name: ${DATASET}_diamond.tsv" >&2
        echo "Please rename the input files so their dataset names are unique." >&2
        exit 1
    fi

    SEEN_DATASETS["$DATASET"]=1
done

mkdir -p "$OUTPUT_DIR"

echo "DIAMOND protein homology search"
echo "Input directory: $INPUT_DIR"
echo "Database: ${DATABASE}.dmnd"
echo "Output directory: $OUTPUT_DIR"
echo "DIAMOND executable: $DIAMOND"
echo "Threads: $THREADS"
echo "Input files found: ${#INPUT_FILES[@]}"
echo

for QUERY in "${INPUT_FILES[@]}"; do
    FILENAME=$(basename "$QUERY")
    DATASET="${FILENAME%.*}"
    OUTPUT="${OUTPUT_DIR}/${DATASET}_diamond.tsv"

    echo "Processing: $FILENAME"

    "$DIAMOND" blastp \
        --query "$QUERY" \
        --db "$DATABASE" \
        --evalue 1e-5 \
        --max-target-seqs 25 \
        --threads "$THREADS" \
        --outfmt 6 qseqid sseqid pident length evalue bitscore \
        --out "$OUTPUT"

    echo "Saved: $OUTPUT"
    echo
done

echo "All DIAMOND searches completed."

