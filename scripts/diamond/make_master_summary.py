
#!/usr/bin/env python3

import argparse
import csv
import re
from pathlib import Path


def read_number(patterns, text, cast=int):
    for pattern in patterns:
        match = re.search(
            pattern,
            text,
            re.IGNORECASE | re.MULTILINE,
        )

        if match:
            return cast(match.group(1).replace(",", "").strip())

    return None


def analyse_dataset(summary_path):
    text = summary_path.read_text()

    dataset = summary_path.name.removesuffix("_analysis_summary.txt")

    total_proteins = read_number(
        [r"Predicted proteins:\s*([\d,]+)"],
        text,
    )

    proteins_with_hits = read_number(
        [
            r"Proteins with at least one reported hit:\s*([\d,]+)",
            r"Proteins with a reported hit:\s*([\d,]+)",
            r"Proteins with hits:\s*([\d,]+)",
        ],
        text,
    )

    proteins_without_hits = read_number(
        [
            r"Proteins without a reported hit:\s*([\d,]+)",
            r"Proteins without a hit:\s*([\d,]+)",
            r"Proteins without hits:\s*([\d,]+)",
        ],
        text,
    )

    hit_percentage = read_number(
        [
            r"Proteins with at least one reported hit:\s*[\d,]+\s*\(([\d.]+)%\)",
            r"Proteins with a reported hit:\s*[\d,]+\s*\(([\d.]+)%\)",
            r"Proteins with hits:\s*[\d,]+\s*\(([\d.]+)%\)",
        ],
        text,
        float,
    )

    distinct_species = read_number(
        [r"Distinct top-hit species:\s*([\d,]+)"],
        text,
    )

    if (
        proteins_without_hits is None
        and total_proteins is not None
        and proteins_with_hits is not None
    ):
        proteins_without_hits = total_proteins - proteins_with_hits

    if (
        hit_percentage is None
        and total_proteins
        and proteins_with_hits is not None
    ):
        hit_percentage = (
            proteins_with_hits / total_proteins
        ) * 100

    species_summary_path = (
        summary_path.parent / f"{dataset}_species_summary.tsv"
    )

    dominant_species = "NA"
    dominant_species_hits = None
    dominant_species_percentage = None

    if species_summary_path.is_file():
        with species_summary_path.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")

            species_rows = list(reader)

        if species_rows:
            dominant = max(
                species_rows,
                key=lambda row: int(row["Best_hit_proteins"]),
            )

            dominant_species = dominant["Species"]
            dominant_species_hits = int(
                dominant["Best_hit_proteins"]
            )
            dominant_species_percentage = float(
                dominant["Percentage_of_hit_proteins"]
            )

    return {
        "Dataset": dataset,
        "Predicted proteins": total_proteins,
        "Proteins with best hit": proteins_with_hits,
        "Proteins without hit": proteins_without_hits,
        "Hit percentage (%)": hit_percentage,
        "Distinct species": distinct_species,
        "Dominant species": dominant_species,
        "Dominant species hits": dominant_species_hits,
        "Dominant species percentage (%)": dominant_species_percentage,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Combine DIAMOND analysis summaries across datasets."
    )

    parser.add_argument(
        "--results-dir",
        required=True,
        type=Path,
        help="Directory containing dataset analysis summaries.",
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=Path("master_diamond_summary.tsv"),
        help="Output master summary TSV file.",
    )

    args = parser.parse_args()

    if not args.results_dir.is_dir():
        parser.error(
            f"Results directory does not exist: {args.results_dir}"
        )

    summary_files = sorted(
        args.results_dir.rglob("*_analysis_summary.txt")
    )

    if not summary_files:
        parser.error(
            f"No analysis summary files found in {args.results_dir}"
        )

    results = [
        analyse_dataset(summary_path)
        for summary_path in summary_files
    ]

    fieldnames = [
        "Dataset",
        "Predicted proteins",
        "Proteins with best hit",
        "Proteins without hit",
        "Hit percentage (%)",
        "Distinct species",
        "Dominant species",
        "Dominant species hits",
        "Dominant species percentage (%)",
    ]

    args.output.parent.mkdir(parents=True, exist_ok=True)

    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(results)

    print(f"Datasets summarised: {len(results)}")
    print(f"Master summary saved to: {args.output}")


if __name__ == "__main__":
    main()

