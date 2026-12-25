
#!/usr/bin/env python3

import argparse
import os
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import yaml

from klv.binner import KLVBinner
from lib.evaluate import bins_by_id, grade_bins, fragment_scores
from lib.fasta import get_sequences


ROOT = Path(__file__).resolve().parent.parent

PROTEIN_DIR = Path(
    os.environ.get("PROTEIN_DIR", "/tmp/klv-data/proteins")
)

TRANSCRIPTOME_DIR = Path(
    os.environ.get(
        "TRANSCRIPTOME_DIR",
        "/tmp/klv-data/transcriptomes/"
        "trimmed_assembled_transcriptomes_named",
    )
)

CONFIG_FILES = [
    ROOT / "config/base_dbv_config.yaml",
    ROOT / "config/base_knn_config.yaml",
    ROOT / "config/base_klv_config.yaml",
]

PREPARE_SCRIPT = ROOT / "scripts/setup/prepare_dust_pair.py"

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


def load_config():
    params = {}

    for config_file in CONFIG_FILES:
        with config_file.open() as handle:
            params.update(yaml.safe_load(handle) or {})

    params["labeled"] = True
    params["prefix_len"] = 7
    params["seed"] = 0

    return params


def get_species_files(org):
    transcriptome = TRANSCRIPTOME_DIR / f"{org}_trimmed.fasta"
    protein = PROTEIN_DIR / f"{org}.fasta"

    if not transcriptome.is_file():
        raise FileNotFoundError(transcriptome)

    if not protein.is_file():
        raise FileNotFoundError(protein)

    return transcriptome, protein


def read_fasta(path):
    records = []
    header = None
    sequence = []

    with path.open() as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence)))

                header = line[1:]
                sequence = []
            else:
                if header is None:
                    raise ValueError(
                        f"Sequence before FASTA header: {path}"
                    )

                sequence.append(line.upper())

    if header is not None:
        records.append((header, "".join(sequence)))

    return records


def load_condition(org_a, org_b, contig_a, contig_b):
    _, protein_a = get_species_files(org_a)
    _, protein_b = get_species_files(org_b)

    sequences_a = get_sequences(
        str(contig_a),
        str(protein_a),
        prefix=org_a[:7],
        label_col=1,
    )

    sequences_b = get_sequences(
        str(contig_b),
        str(protein_b),
        prefix=org_b[:7],
        label_col=1,
    )

    sequences = sequences_a + sequences_b

    if not sequences:
        raise ValueError("No matched sequences loaded.")

    ids = [s.seq_id for s in sequences]

    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate sequence IDs detected.")

    return sequences


def run_klv(sequences, params):
    shuffled = random.Random(
        params["seed"]
    ).sample(sequences, len(sequences))

    binner = KLVBinner(**params)
    binner.sequences = shuffled

    start = time.perf_counter()
    binner.run()
    runtime = time.perf_counter() - start

    bins, unassigned = bins_by_id(binner.sequences)

    membership = {}

    for index, members in enumerate(bins, start=1):
        for seq_id in members:
            membership[seq_id] = f"B{index:04d}"

    for seq_id in unassigned:
        membership[seq_id] = "UNASSIGNED"

    expected = {s.seq_id for s in sequences}

    if set(membership) != expected:
        raise ValueError("Final membership does not match input IDs.")

    return bins, unassigned, membership, runtime


def calculate_accuracy(bins):
    assigned = sum(len(members) for members in bins)

    if not assigned:
        return 0.0

    correct = 0

    for members in bins:
        counts = {}

        for seq_id in members:
            species = seq_id[:7]
            counts[species] = counts.get(species, 0) + 1

        correct += max(counts.values())

    return correct / assigned


def report_condition(name, bins, unassigned, runtime, total):
    print(f"\n--- {name} RESULTS ---")
    print(f"Runtime: {runtime / 60:.2f} minutes")
    print(f"Total sequences: {total}")
    print(f"Assigned sequences: {total - len(unassigned)}")
    print(f"Unassigned sequences: {len(unassigned)}")
    print(f"Number of bins: {len(bins)}")
    print(f"Accuracy: {calculate_accuracy(bins):.6f}")
    print(
        f"Unassigned fraction: "
        f"{len(unassigned) / total:.6f}"
        if total else "Unassigned fraction: N/A"
    )

    print("Grade:", grade_bins(bins, unassigned, prefix_len=7))
    print(
        "Fragmentation:",
        fragment_scores(bins, unassigned, prefix_len=7),
    )


def report_masking(original_a, original_b, masked):
    expected = original_a + original_b

    if len(expected) != len(masked):
        raise ValueError("DUST changed the number of FASTA records.")

    if [h for h, _ in expected] != [h for h, _ in masked]:
        raise ValueError("DUST changed FASTA headers or record order.")

    for species, records, offset in (
        ("Species A", original_a, 0),
        ("Species B", original_b, len(original_a)),
    ):
        total = 0
        newly_masked = 0

        for index, (_, original_seq) in enumerate(records):
            masked_seq = masked[offset + index][1]

            if len(original_seq) != len(masked_seq):
                raise ValueError("DUST changed sequence length.")

            total += len(original_seq)

            newly_masked += sum(
                old != "N" and new == "N"
                for old, new in zip(original_seq, masked_seq)
            )

        percentage = (
            100 * newly_masked / total if total else 0
        )

        print(
            f"{species}: {newly_masked:,} newly masked bases "
            f"({percentage:.4f}%)"
        )


def compare_memberships(standard, dust):
    if standard.keys() != dust.keys():
        missing_from_dust = set(standard) - set(dust)
        missing_from_standard = set(dust) - set(standard)

        raise ValueError(
            "Standard and DUST sequence IDs differ. "
            f"Missing from DUST: {len(missing_from_dust)}; "
            f"missing from standard: {len(missing_from_standard)}."
        )

    standard_bins = {}
    dust_bins = {}

    for seq_id, bin_id in standard.items():
        if bin_id != "UNASSIGNED":
            standard_bins.setdefault(bin_id, set()).add(seq_id)

    for seq_id, bin_id in dust.items():
        if bin_id != "UNASSIGNED":
            dust_bins.setdefault(bin_id, set()).add(seq_id)

    counts = {
        "exact_bin_preserved": 0,
        "bin_composition_changed": 0,
        "unassigned_both": 0,
        "unassigned_after_dust": 0,
        "assigned_after_dust": 0,
    }

    for seq_id in standard:
        a = standard[seq_id]
        b = dust[seq_id]

        if a == "UNASSIGNED" and b == "UNASSIGNED":
            status = "unassigned_both"
        elif a == "UNASSIGNED":
            status = "assigned_after_dust"
        elif b == "UNASSIGNED":
            status = "unassigned_after_dust"
        elif standard_bins[a] == dust_bins[b]:
            status = "exact_bin_preserved"
        else:
            status = "bin_composition_changed"

        counts[status] += 1

    print("\n--- BIN MEMBERSHIP COMPARISON ---")

    for key, value in counts.items():
        print(f"{key}: {value:,}")

    return counts


def run_pair(pair_id, category, org_a, org_b, params):
    print("\n" + "=" * 75)
    print(f"PAIR {pair_id}/10: {org_a} + {org_b}")
    print(f"Category: {category}")
    print("=" * 75, flush=True)

    transcript_a, _ = get_species_files(org_a)
    transcript_b, _ = get_species_files(org_b)

    original_a = read_fasta(transcript_a)
    original_b = read_fasta(transcript_b)

    print("\nCONDITION 1: STANDARD KLV", flush=True)

    standard_sequences = load_condition(
        org_a, org_b, transcript_a, transcript_b
    )

    standard_ids = [s.seq_id for s in standard_sequences]

    standard_bins, standard_unassigned, standard_membership, standard_time = (
        run_klv(standard_sequences, params)
    )

    report_condition(
        "STANDARD KLV",
        standard_bins,
        standard_unassigned,
        standard_time,
        len(standard_ids),
    )

    print("\nPREPARING TEMPORARY DUST INPUTS", flush=True)

    with tempfile.TemporaryDirectory(
        prefix=f"klv_dust_pair_{pair_id:02d}_"
    ) as temporary_directory:

        temp_dir = Path(temporary_directory)

        subprocess.run(
            [
                sys.executable,
                str(PREPARE_SCRIPT),
                "--species-a", str(transcript_a),
                "--species-b", str(transcript_b),
                "--output-dir", str(temp_dir),
            ],
            check=True,
        )

        masked_combined = read_fasta(
            temp_dir / "combined_dust_masked.fasta"
        )

        report_masking(
            original_a,
            original_b,
            masked_combined,
        )

        masked_a = temp_dir / "species_a_dust_masked.fasta"
        masked_b = temp_dir / "species_b_dust_masked.fasta"

        print("\nCONDITION 2: DUST-KLV", flush=True)

        dust_sequences = load_condition(
            org_a, org_b, masked_a, masked_b
        )

        dust_ids = [s.seq_id for s in dust_sequences]

        if standard_ids != dust_ids:
            raise ValueError(
                "Standard and DUST input sequence IDs/order differ."
            )

        dust_bins, dust_unassigned, dust_membership, dust_time = (
            run_klv(dust_sequences, params)
        )

        report_condition(
            "DUST-KLV",
            dust_bins,
            dust_unassigned,
            dust_time,
            len(dust_ids),
        )

        compare_memberships(
            standard_membership,
            dust_membership,
        )

    print(
        "\nTemporary DUST files removed for this pair.",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(
        description="Temporary low-storage standard KLV vs DUST-KLV experiment."
    )

    parser.add_argument(
        "--pair-id",
        type=int,
        default=0,
        help="Run one pair (1-10); 0 runs all ten.",
    )

    args = parser.parse_args()

    if not 0 <= args.pair_id <= len(PAIRS):
        parser.error("--pair-id must be between 0 and 10.")

    if not PROTEIN_DIR.is_dir():
        raise FileNotFoundError(PROTEIN_DIR)

    if not TRANSCRIPTOME_DIR.is_dir():
        raise FileNotFoundError(TRANSCRIPTOME_DIR)

    if not PREPARE_SCRIPT.is_file():
        raise FileNotFoundError(PREPARE_SCRIPT)

    params = load_config()

    print("=" * 75)
    print("mrnabin: TEMPORARY STANDARD KLV vs DUST-KLV")
    print("No result files or bin FASTA exports will be saved.")
    print("Original mrnabin source files will not be modified.")
    print(f"Random seed: {params['seed']}")
    print("=" * 75, flush=True)

    selected = (
        [(args.pair_id, *PAIRS[args.pair_id - 1])]
        if args.pair_id
        else [
            (index, *pair)
            for index, pair in enumerate(PAIRS, start=1)
        ]
    )

    for pair_id, category, org_a, org_b in selected:
        run_pair(
            pair_id,
            category,
            org_a,
            org_b,
            params,
        )

    print("\nALL SELECTED PAIRS COMPLETED.", flush=True)


if __name__ == "__main__":
    main()