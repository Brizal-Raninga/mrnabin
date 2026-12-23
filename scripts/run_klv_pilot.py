import csv
import os
import random
import re
import sys
import time
from pathlib import Path

import yaml

from klv.binner import KLVBinner
from lib.encoded_sequences import Sequence
from lib.evaluate import bins_by_id, grade_bins, fragment_scores
from lib.fasta import get_sequences, process_contigs, process_peptides


# =========================================================
# 1. DATA LOCATIONS
# =========================================================

RUNNER_TEMP = Path(os.environ.get("RUNNER_TEMP", "/tmp"))

PROTEIN_DIR = Path(
    os.environ.get(
        "PROTEIN_DIR",
        os.environ.get(
            "KLV_PROTEIN_DIR",
            str(RUNNER_TEMP / "klv-data" / "proteins"),
        ),
    )
)

TRANSCRIPTOME_DIR = Path(
    os.environ.get(
        "TRANSCRIPTOME_DIR",
        os.environ.get(
            "KLV_TRANSCRIPTOME_DIR",
            str(
                RUNNER_TEMP
                / "klv-data"
                / "transcriptomes"
                / "trimmed_assembled_transcriptomes_named"
            ),
        ),
    )
)

OUTPUT_FILE = Path(
    os.environ.get(
        "OUTPUT_FILE",
        os.environ.get("KLV_RESULTS_PATH", "klv_pilot_results.csv"),
    )
)


# =========================================================
# 2. TEN SELECTED SPECIES PAIRS
# =========================================================

PAIRS = [
    ("same_genus", "EP00090_Calanus_glacialis",
     "EP00091_Calanus_sinicus"),

    ("same_genus", "EP01059_Diplonema_ambulator",
     "EP01064_Diplonema_japonicum"),

    ("same_genus", "EP00830_Metopus_es",
     "EP00831_Metopus_contortus"),

    ("same_genus", "EP00656_Telonema_subtile",
     "EP00657_Telonema_sp_P-1"),

    ("intermediate", "EP00004_Rigifila_ramosa",
     "EP00029_Vermamoeba_vermiformis"),

    ("intermediate", "EP01117_Protostelium_nocturnum",
     "EP01118_Nematostelium_gracile"),

    ("intermediate", "EP01012_Entosiphon_sulcatum",
     "EP01013_Petalomonas_cantuscygni"),

    ("distant", "EP00002_Diphylleia_rotans",
     "EP00003_Mantamonas_plastica"),

    ("distant", "EP00168_Porphyra_purpurea",
     "EP00669_Euglena_mutabilis"),

    ("distant", "EP00475_Leptophrys_vorax",
     "EP01028_Stygiella_incarcerata"),
]


# =========================================================
# 3. ORIGINAL CONFIGURATION
# =========================================================

CONFIG_FILES = [
    "config/base_dbv_config.yaml",
    "config/base_knn_config.yaml",
    "config/base_klv_config.yaml",
]


def load_config():
    params = {}

    for config_file in CONFIG_FILES:
        with open(config_file) as f:
            params.update(yaml.safe_load(f) or {})

    params["labeled"] = True
    params["prefix_len"] = 7
    params["seed"] = 0

    return params


# =========================================================
# 4. CHECK AND LOAD ONE SPECIES
# =========================================================

def get_species_files(org):

    contig_file = TRANSCRIPTOME_DIR / f"{org}_trimmed.fasta"
    protein_file = PROTEIN_DIR / f"{org}.fasta"

    if not contig_file.is_file():
        raise FileNotFoundError(
            f"Missing transcriptome: {contig_file}"
        )

    if not protein_file.is_file():
        raise FileNotFoundError(
            f"Missing protein file: {protein_file}"
        )

    return contig_file, protein_file


def inspect_species(org):

    contig_file, protein_file = get_species_files(org)

    raw_labels = [
        label[:25]
        for label, sequence in process_contigs(
            str(contig_file),
            label_col=1,
        )
    ]

    # Use the original mrnabin protein-header parser.
    # Malformed headers must raise an error.
    # Never guess missing strand orientations.
    orientation = process_peptides(str(protein_file))

    raw_ids = set(raw_labels)

    matched = sum(
        1 for label in raw_labels if label in orientation
    )

    stats = {
        "total": len(raw_labels),
        "loaded": matched,
        "unmatched": len(raw_labels) - matched,
        "protein_only": len(set(orientation) - raw_ids),
    }

    return stats


def preflight():

    print("\n" + "=" * 70)
    print("mrnabin KLV DATA PREFLIGHT")
    print("=" * 70)

    checked = set()

    for pair_id, (category, org_a, org_b) in enumerate(
        PAIRS,
        start=1,
    ):

        for org in (org_a, org_b):

            if org in checked:
                continue

            stats = inspect_species(org)

            print(
                f"{org}: "
                f"total={stats['total']}, "
                f"matched={stats['loaded']}, "
                f"unmatched={stats['unmatched']}, "
                f"protein_only={stats['protein_only']}",
                flush=True,
            )

            checked.add(org)

    print(
        f"\nPreflight passed: {len(checked)} selected species checked.",
        flush=True,
    )


def load_species(org):

    contig_file, protein_file = get_species_files(org)

    raw_labels = [
        label[:25]
        for label, sequence in process_contigs(
            str(contig_file),
            label_col=1,
        )
    ]

    # Original mrnabin protein-header parser.
    orientation = process_peptides(str(protein_file))

    raw_ids = set(raw_labels)

    matched = sum(
        1 for label in raw_labels if label in orientation
    )

    # Original mrnabin encoded sequence loader.
    sequences = get_sequences(
        str(contig_file),
        str(protein_file),
        prefix=org[:7],
        label_col=1,
    )

    if len(sequences) != matched:
        raise ValueError(
            f"{org}: expected {matched} matched contigs "
            f"but loader returned {len(sequences)}"
        )

    stats = {
        "total": len(raw_labels),
        "loaded": len(sequences),
        "unmatched": len(raw_labels) - matched,
        "protein_only": len(set(orientation) - raw_ids),
    }

    return sequences, stats


# =========================================================
# 5. PARSE mrnabin METRICS
# =========================================================

def parse_grade(grade):

    pattern = (
        r"Num bins: (\d+) "
        r"Correct: (\d+)/(\d+) "
        r"\(([0-9.]+)\) "
        r"Unassigned: (\d+) "
        r"\(([0-9.]+)\) "
        r"Top bins: (.*)"
    )

    match = re.search(pattern, grade)

    if not match:
        raise ValueError(
            f"Could not parse grade output: {grade}"
        )

    return {
        "num_bins": int(match.group(1)),
        "correct": int(match.group(2)),
        "assigned": int(match.group(3)),
        "accuracy": float(match.group(4)),
        "unassigned": int(match.group(5)),
        "unassigned_fraction": float(match.group(6)),
        "top_bins": match.group(7),
    }


def parse_fragments(fragment_output):

    return {
        key: float(value)
        for key, value in re.findall(
            r"([\w@]+):([0-9.]+)",
            fragment_output,
        )
    }


# =========================================================
# 6. CSV OUTPUT AND CHECKPOINTS
# =========================================================

FIELDS = [
    "pair_id",
    "category",
    "species_a",
    "species_b",
    "status",
    "error",
    "runtime_seconds",
    "total_contigs",
    "loaded_contigs",
    "num_bins",
    "correct",
    "assigned",
    "accuracy",
    "unassigned",
    "unassigned_fraction",
    "n90",
    "r@2",
    "r@4",
    "r@16",
    "r@64",
    "worst1",
    "worst4",
    "top_bins",
    "grade_output",
    "fragment_output",
    "species_a_total",
    "species_a_loaded",
    "species_a_unmatched",
    "species_a_protein_only",
    "species_b_total",
    "species_b_loaded",
    "species_b_unmatched",
    "species_b_protein_only",
]


def save_checkpoint(results):

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with open(OUTPUT_FILE, "w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=FIELDS,
        )

        writer.writeheader()
        writer.writerows(results)

    print(
        f"Checkpoint saved: {OUTPUT_FILE}",
        flush=True,
    )


def load_previous_results():

    if not OUTPUT_FILE.is_file():
        return {}

    previous = {}

    with open(OUTPUT_FILE, newline="") as f:

        reader = csv.DictReader(f)

        if reader.fieldnames != FIELDS:
            raise ValueError(
                "Existing results CSV has an unexpected format. "
                "Preserve it and investigate before restarting."
            )

        for row in reader:
            previous[row["pair_id"]] = row

    return previous


# =========================================================
# 7. RUN ONE PAIR
# =========================================================

def run_pair(pair_id, category, org_a, org_b, params):

    start = time.perf_counter()

    row = {
        "pair_id": str(pair_id),
        "category": category,
        "species_a": org_a,
        "species_b": org_b,
        "status": "ERROR",
        "error": "",
    }

    try:

        print("\n" + "=" * 70)
        print(f"PAIR {pair_id}/10: {org_a} + {org_b}")
        print(f"Category: {category}")
        print("=" * 70, flush=True)

        sequences_a, stats_a = load_species(org_a)
        sequences_b, stats_b = load_species(org_b)

        row.update({
            "species_a_total": stats_a["total"],
            "species_a_loaded": stats_a["loaded"],
            "species_a_unmatched": stats_a["unmatched"],
            "species_a_protein_only": stats_a["protein_only"],
            "species_b_total": stats_b["total"],
            "species_b_loaded": stats_b["loaded"],
            "species_b_unmatched": stats_b["unmatched"],
            "species_b_protein_only": stats_b["protein_only"],
        })

        sequences: list[Sequence] = sequences_a + sequences_b

        row["total_contigs"] = (
            stats_a["total"] + stats_b["total"]
        )

        row["loaded_contigs"] = len(sequences)

        if not sequences:
            raise ValueError(
                "No sequences available for this pair"
            )

        # Match original mrnabin shuffle behavior.
        sequences = random.Random(
            params["seed"]
        ).sample(
            sequences,
            len(sequences),
        )

        # Every pair gets fresh Sequence objects.
        binner = KLVBinner(**params)
        binner.sequences = sequences

        print(
            f"Loaded {len(sequences)} sequences. Starting KLV...",
            flush=True,
        )

        binner.run()

        bins, unassigned = bins_by_id(
            binner.sequences
        )

        grade = grade_bins(
            bins,
            unassigned,
            prefix_len=7,
        )

        fragments = fragment_scores(
            bins,
            unassigned,
            prefix_len=7,
        )

        row.update(parse_grade(grade))
        row.update(parse_fragments(fragments))

        row["grade_output"] = grade
        row["fragment_output"] = fragments

        row["status"] = "SUCCESS"

        print("\nRESULT:")
        print(grade)
        print(fragments)

    except Exception as exc:

        row["error"] = (
            f"{type(exc).__name__}: {exc}"
        )

        print(
            f"\nERROR in pair {pair_id}: {row['error']}",
            flush=True,
        )

    finally:

        row["runtime_seconds"] = round(
            time.perf_counter() - start,
            2,
        )

        print(
            f"Runtime: {row['runtime_seconds']} seconds",
            flush=True,
        )

    return row


# =========================================================
# 8. MAIN WITH RESUME SUPPORT
# =========================================================

def main():

    print("=" * 70)
    print("mrnabin KLV PILOT")
    print("=" * 70)

    print(f"Protein directory: {PROTEIN_DIR}")
    print(f"Transcriptome directory: {TRANSCRIPTOME_DIR}")
    print(f"Output file: {OUTPUT_FILE}")

    if not PROTEIN_DIR.is_dir():
        raise FileNotFoundError(
            f"Protein directory does not exist: {PROTEIN_DIR}"
        )

    if not TRANSCRIPTOME_DIR.is_dir():
        raise FileNotFoundError(
            f"Transcriptome directory does not exist: {TRANSCRIPTOME_DIR}"
        )

    # Validate every selected species before starting KLV.
    # This catches malformed protein headers early.
    preflight()

    params = load_config()

    print("\nKLV configuration:")

    for key, value in params.items():
        print(f"  {key}: {value}")

    previous = load_previous_results()

    results = []

    successful = {
        pair_id
        for pair_id, row in previous.items()
        if row.get("status") == "SUCCESS"
    }

    print(
        f"\nPreviously completed successful pairs: "
        f"{len(successful)}"
    )

    for pair_id, (category, org_a, org_b) in enumerate(
        PAIRS,
        start=1,
    ):

        pair_key = str(pair_id)

        # Preserve completed successful results.
        if pair_key in successful:

            print(
                f"\nSkipping pair {pair_id}/10: "
                f"already completed successfully."
            )

            results.append(previous[pair_key])
            continue

        # Failed or missing pairs are executed again.
        result = run_pair(
            pair_id,
            category,
            org_a,
            org_b,
            params,
        )

        results.append(result)

        # Save after every pair.
        save_checkpoint(results)

    # Ensure final CSV includes all pairs in order.
    save_checkpoint(results)

    successful_count = sum(
        row["status"] == "SUCCESS"
        for row in results
    )

    failed_count = len(results) - successful_count

    print("\n" + "=" * 70)
    print("mrnabin KLV PILOT COMPLETED")
    print("=" * 70)

    print(f"Total pairs: {len(results)}")
    print(f"Successful: {successful_count}")
    print(f"Failed: {failed_count}")
    print(f"Results: {OUTPUT_FILE}")

    print("\nPAIR SUMMARY:")

    for row in results:

        print(
            f"Pair {row['pair_id']}: "
            f"{row['status']} | "
            f"{row['species_a']} + {row['species_b']} | "
            f"Accuracy: {row.get('accuracy', 'N/A')}"
        )

    # Preserve the CSV, but make failed pairs visible to Actions.
    if failed_count:
        print(
            "\nKLV PILOT FINISHED WITH FAILED PAIRS.",
            flush=True,
        )
        sys.exit(1)


if __name__ == "__main__":
    main()