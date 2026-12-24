#!/usr/bin/env python3

import argparse
import subprocess
import sys
from pathlib import Path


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
                        f"Sequence found before FASTA header in {path}"
                    )
                sequence.append(line)

    if header is not None:
        records.append((header, "".join(sequence)))

    return records


def write_fasta(records, path):
    with path.open("w") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")

            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def validate_records(records, label):
    if not records:
        raise ValueError(f"{label} contains no FASTA sequences.")

    identifiers = [header.split()[0] for header, _ in records]

    if any(not identifier for identifier in identifiers):
        raise ValueError(f"{label} contains an empty sequence identifier.")

    if len(identifiers) != len(set(identifiers)):
        raise ValueError(f"{label} contains duplicate sequence identifiers.")

    if any(not sequence for _, sequence in records):
        raise ValueError(f"{label} contains an empty sequence.")

    return identifiers


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Combine two species FASTA files, apply DUST hard masking, "
            "and split the masked sequences back by species."
        )
    )

    parser.add_argument("--species-a", required=True)
    parser.add_argument("--species-b", required=True)
    parser.add_argument("--output-dir", required=True)

    args = parser.parse_args()

    species_a = Path(args.species_a)
    species_b = Path(args.species_b)
    output_dir = Path(args.output_dir)

    if not species_a.is_file() or not species_b.is_file():
        sys.exit("ERROR: One or both input FASTA files do not exist.")

    if species_a.resolve() == species_b.resolve():
        sys.exit("ERROR: Species A and B must be different files.")

    output_dir.mkdir(parents=True, exist_ok=True)

    print("Reading original FASTA files...")

    try:
        records_a = read_fasta(species_a)
        records_b = read_fasta(species_b)

        ids_a = validate_records(records_a, "Species A")
        ids_b = validate_records(records_b, "Species B")

    except (OSError, ValueError) as error:
        sys.exit(f"ERROR: {error}")

    duplicates = set(ids_a) & set(ids_b)

    if duplicates:
        sys.exit(
            "ERROR: Duplicate sequence IDs between species: "
            f"{sorted(duplicates)[:10]}"
        )

    combined = records_a + records_b

    combined_path = output_dir / "combined_original.fasta"
    masked_path = output_dir / "combined_dust_masked.fasta"

    original_a_path = output_dir / "species_a_original.fasta"
    original_b_path = output_dir / "species_b_original.fasta"

    masked_a_path = output_dir / "species_a_dust_masked.fasta"
    masked_b_path = output_dir / "species_b_dust_masked.fasta"

    print(f"Species A sequences: {len(records_a)}")
    print(f"Species B sequences: {len(records_b)}")
    print(f"Combined sequences: {len(combined)}")

    print("Saving original FASTA files...")

    write_fasta(records_a, original_a_path)
    write_fasta(records_b, original_b_path)
    write_fasta(combined, combined_path)

    script_dir = Path(__file__).resolve().parent
    dust_script = script_dir / "run_dust_masking.sh"

    if not dust_script.is_file():
        sys.exit(f"ERROR: DUST script not found: {dust_script}")

    print("Applying DUST hard masking to combined FASTA...")

    subprocess.run(
        [
            "bash",
            str(dust_script),
            str(combined_path),
            str(masked_path),
        ],
        check=True,
    )

    print("Validating masked FASTA...")

    masked_records = read_fasta(masked_path)

    masked_ids = validate_records(masked_records, "DUST-masked FASTA")
    original_ids = ids_a + ids_b

    if original_ids != masked_ids:
        sys.exit(
            "ERROR: Sequence IDs or order changed during DUST masking."
        )

    original_lengths = [len(sequence) for _, sequence in combined]
    masked_lengths = [len(sequence) for _, sequence in masked_records]

    if original_lengths != masked_lengths:
        sys.exit(
            "ERROR: Sequence lengths changed during DUST masking."
        )

    masked_by_id = {
        header.split()[0]: sequence
        for header, sequence in masked_records
    }

    # Retain original headers and order when splitting by species.
    masked_a = [
        (header, masked_by_id[header.split()[0]])
        for header, _ in records_a
    ]

    masked_b = [
        (header, masked_by_id[header.split()[0]])
        for header, _ in records_b
    ]

    print("Writing species-specific masked FASTA files...")

    write_fasta(masked_a, masked_a_path)
    write_fasta(masked_b, masked_b_path)

    print("\nPair preparation completed successfully.")
    print(f"Original combined: {combined_path}")
    print(f"Masked combined:   {masked_path}")
    print(f"Species A original: {original_a_path}")
    print(f"Species A masked:   {masked_a_path}")
    print(f"Species B original: {original_b_path}")
    print(f"Species B masked:   {masked_b_path}")
    print(f"Total sequences: {len(combined)}")


if __name__ == "__main__":
    main()
