
#!/usr/bin/env python3

import argparse
import csv
import re
from pathlib import Path


def count_fasta_proteins(fasta_path):
    count = 0

    with fasta_path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1

    return count


def parse_species(subject_id):
    """
    Parse species names from standard EukProt subject IDs:
    EP<number>_<species_name>_P<number>.

    Adapt this function when using a different reference database.
    """
    match = re.match(r"^EP\d+_(.+)_P\d+$", subject_id)

    if match:
        return match.group(1).replace("_", " ")

    return "Unparsed_subject_ID"


def read_best_hits(diamond_path):
    """
    Select one best hit per query protein.

    Selection:
    1. Highest bit score.
    2. Lowest E-value when bit scores are tied.
    """
    best_hits = {}

    with diamond_path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")

        for line_number, row in enumerate(reader, start=1):
            if len(row) != 6:
                raise ValueError(
                    f"Expected 6 columns in DIAMOND output at "
                    f"line {line_number}; found {len(row)}."
                )

            query_id, subject_id, pident, length, evalue, bitscore = row

            try:
                hit = {
                    "qseqid": query_id,
                    "sseqid": subject_id,
                    "pident": float(pident),
                    "length": int(length),
                    "evalue": float(evalue),
                    "bitscore": float(bitscore),
                    "species": parse_species(subject_id),
                }
            except ValueError as error:
                raise ValueError(
                    f"Invalid numeric value in DIAMOND output "
                    f"at line {line_number}: {error}"
                ) from error

            previous = best_hits.get(query_id)

            if (
                previous is None
                or hit["bitscore"] > previous["bitscore"]
                or (
                    hit["bitscore"] == previous["bitscore"]
                    and hit["evalue"] < previous["evalue"]
                )
            ):
                best_hits[query_id] = hit

    return best_hits


def write_best_hits(best_hits, output_path):
    fieldnames = [
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "evalue",
        "bitscore",
        "species",
    ]

    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )

        writer.writeheader()

        for query_id in sorted(best_hits):
            writer.writerow(best_hits[query_id])


def write_species_summary(best_hits, output_path, total_hits):
    species_counts = {}

    for hit in best_hits.values():
        species = hit["species"]
        species_counts[species] = species_counts.get(species, 0) + 1

    fieldnames = [
        "Species",
        "Best_hit_proteins",
        "Percentage_of_hit_proteins",
    ]

    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )

        writer.writeheader()

        for species, count in sorted(
            species_counts.items(),
            key=lambda item: (-item[1], item[0]),
        ):
            percentage = (
                (count / total_hits) * 100
                if total_hits > 0
                else 0
            )

            writer.writerow({
                "Species": species,
                "Best_hit_proteins": count,
                "Percentage_of_hit_proteins": f"{percentage:.2f}",
            })


def write_analysis_summary(
    dataset,
    total_proteins,
    total_hits,
    output_path,
):
    proteins_without_hits = total_proteins - total_hits

    hit_percentage = (
        (total_hits / total_proteins) * 100
        if total_proteins > 0
        else 0
    )

    no_hit_percentage = (
        (proteins_without_hits / total_proteins) * 100
        if total_proteins > 0
        else 0
    )

    species_count = 0

    with output_path.open("w") as handle:
        handle.write(f"Dataset: {dataset}\n")
        handle.write(f"Predicted proteins: {total_proteins}\n")
        handle.write(
            f"Proteins with at least one reported hit: "
            f"{total_hits} ({hit_percentage:.2f}%)\n"
        )
        handle.write(
            f"Proteins without a reported hit: "
            f"{proteins_without_hits} ({no_hit_percentage:.2f}%)\n"
        )


def main():
    parser = argparse.ArgumentParser(
        description="Analyse DIAMOND protein homology search results."
    )

    parser.add_argument(
        "--dataset",
        required=True,
        help="Dataset name used in output filenames.",
    )

    parser.add_argument(
        "--proteins",
        required=True,
        type=Path,
        help="Input protein FASTA file.",
    )

    parser.add_argument(
        "--diamond-tsv",
        required=True,
        type=Path,
        help="Six-column DIAMOND output TSV file.",
    )

    parser.add_argument(
        "--outdir",
        required=True,
        type=Path,
        help="Directory for analysis output files.",
    )

    args = parser.parse_args()

    if not args.proteins.is_file():
        parser.error(f"Protein FASTA file not found: {args.proteins}")

    if not args.diamond_tsv.is_file():
        parser.error(f"DIAMOND output file not found: {args.diamond_tsv}")

    total_proteins = count_fasta_proteins(args.proteins)

    if total_proteins == 0:
        parser.error("No protein sequences found in the input FASTA file.")

    best_hits = read_best_hits(args.diamond_tsv)
    total_hits = len(best_hits)

    if total_hits > total_proteins:
        parser.error(
            "Number of unique query proteins in DIAMOND output "
            "exceeds the number of proteins in the input FASTA."
        )

    args.outdir.mkdir(parents=True, exist_ok=True)

    best_hits_path = args.outdir / f"{args.dataset}_best_hits.tsv"
    species_summary_path = args.outdir / f"{args.dataset}_species_summary.tsv"
    analysis_summary_path = args.outdir / f"{args.dataset}_analysis_summary.txt"

    write_best_hits(best_hits, best_hits_path)

    write_species_summary(
        best_hits,
        species_summary_path,
        total_hits,
    )

    write_analysis_summary(
        args.dataset,
        total_proteins,
        total_hits,
        analysis_summary_path,
    )

    # Add the distinct species count to the analysis summary.
    distinct_species = len({
        hit["species"] for hit in best_hits.values()
    })

    with analysis_summary_path.open("a") as handle:
        handle.write(f"Distinct top-hit species: {distinct_species}\n")

    print(f"Dataset: {args.dataset}")
    print(f"Predicted proteins: {total_proteins}")
    print(f"Proteins with hits: {total_hits}")
    print(f"Proteins without hits: {total_proteins - total_hits}")
    print(f"Distinct top-hit species: {distinct_species}")
    print(f"Analysis results saved in: {args.outdir}")


if __name__ == "__main__":
    main()

