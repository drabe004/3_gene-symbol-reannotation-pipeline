#!/usr/bin/env python3

from pathlib import Path
import argparse
import pandas as pd
import sys


def extract_gene_number(value: str) -> str:
    """
    Extract the shared GeneRax identifier.

    Example:
        10024_generax-Gene-26__slc32a1__ENSDARG...
        -> 10024_generax-Gene-26
    """
    if pd.isna(value):
        return ""

    return str(value).split("__", 1)[0].strip()


def build_reannotation_lookup(reannotation_file: Path) -> dict:
    reannotation = pd.read_csv(
        reannotation_file,
        dtype=str,
    )

    required_columns = {
        "Filename",
        "suggested_symbol",
    }

    missing = required_columns - set(reannotation.columns)

    if missing:
        sys.exit(
            "ERROR: Reannotation file is missing columns: "
            + ", ".join(sorted(missing))
        )

    reannotation["GeneNumberFull_match"] = (
        reannotation["Filename"].apply(extract_gene_number)
    )

    # Ignore rows without a usable match ID or suggested symbol.
    reannotation["suggested_symbol"] = (
        reannotation["suggested_symbol"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    reannotation = reannotation[
        reannotation["GeneNumberFull_match"].ne("")
        & reannotation["suggested_symbol"].ne("")
    ].copy()

    duplicate_mask = reannotation[
        "GeneNumberFull_match"
    ].duplicated(keep=False)

    if duplicate_mask.any():
        duplicates = reannotation.loc[
            duplicate_mask,
            [
                "GeneNumberFull_match",
                "suggested_symbol",
            ],
        ].sort_values("GeneNumberFull_match")

        print(
            "ERROR: Duplicate GeneRax identifiers found "
            "in the reannotation file:",
            file=sys.stderr,
        )

        print(
            duplicates.to_string(index=False),
            file=sys.stderr,
        )

        sys.exit("No files were written.")

    return dict(
        zip(
            reannotation["GeneNumberFull_match"],
            reannotation["suggested_symbol"],
        )
    )


def reannotate_file(
    results_file: Path,
    output_file: Path,
    reannotation_lookup: dict,
) -> tuple[int, int]:
    results = pd.read_csv(
        results_file,
        dtype=str,
    )

    if "GeneSymbol" not in results.columns:
        raise ValueError(
            "Missing required column: GeneSymbol"
        )

    if "GeneNumberFull" in results.columns:
        match_ids = (
            results["GeneNumberFull"]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    elif "Filename" in results.columns:
        match_ids = results["Filename"].apply(
            extract_gene_number
        )

    else:
        raise ValueError(
            "Missing both GeneNumberFull and Filename columns"
        )

    matched_symbols = match_ids.map(
        reannotation_lookup
    )

    valid_match = (
        matched_symbols.notna()
        & matched_symbols.astype(str).str.strip().ne("")
    )

    # Start with the original symbol.
    results["Reannotated_Gene_Symbol"] = (
        results["GeneSymbol"]
    )

    # Replace only rows found in the reannotation lookup.
    results.loc[
        valid_match,
        "Reannotated_Gene_Symbol",
    ] = matched_symbols.loc[valid_match]

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    results.to_csv(
        output_file,
        index=False,
    )

    return len(results), int(valid_match.sum())


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Reannotate all selection-results CSV files "
            "in a directory."
        )
    )

    parser.add_argument(
        "reannotation_file",
        type=Path,
        help=(
            "CSV containing Filename and suggested_symbol"
        ),
    )

    parser.add_argument(
        "input_directory",
        type=Path,
        help=(
            "Directory containing selection-results CSV files"
        ),
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help=(
            "Output directory. Default: same as input directory"
        ),
    )

    args = parser.parse_args()

    if not args.reannotation_file.is_file():
        sys.exit(
            f"ERROR: Reannotation file not found: "
            f"{args.reannotation_file}"
        )

    if not args.input_directory.is_dir():
        sys.exit(
            f"ERROR: Input directory not found: "
            f"{args.input_directory}"
        )

    output_directory = (
        args.outdir
        if args.outdir is not None
        else args.input_directory
    )

    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    reannotation_lookup = build_reannotation_lookup(
        args.reannotation_file
    )

    csv_files = sorted(
        path
        for path in args.input_directory.glob("*.csv")
        if not path.name.endswith("_reannotated.csv")
        and path.resolve() != args.reannotation_file.resolve()
    )

    if not csv_files:
        sys.exit(
            f"ERROR: No eligible CSV files found in "
            f"{args.input_directory}"
        )

    completed = []
    failed = []

    for results_file in csv_files:
        output_file = output_directory / (
            f"{results_file.stem}_reannotated.csv"
        )

        try:
            row_count, match_count = reannotate_file(
                results_file=results_file,
                output_file=output_file,
                reannotation_lookup=reannotation_lookup,
            )

            completed.append(
                (
                    results_file.name,
                    output_file.name,
                    row_count,
                    match_count,
                )
            )

            print(
                f"{results_file.name}: "
                f"{match_count}/{row_count} rows reannotated"
            )

        except Exception as exc:
            failed.append(
                (
                    results_file.name,
                    str(exc),
                )
            )

            print(
                f"WARNING: Skipping {results_file.name}: "
                f"{exc}",
                file=sys.stderr,
            )

    print()
    print(f"CSV files found:       {len(csv_files)}")
    print(f"Files written:         {len(completed)}")
    print(f"Files skipped/failed:  {len(failed)}")
    print(f"Output directory:      {output_directory}")

    if failed:
        print(
            "\nSkipped files:",
            file=sys.stderr,
        )

        for filename, error in failed:
            print(
                f"  {filename}: {error}",
                file=sys.stderr,
            )

        sys.exit(1)


if __name__ == "__main__":
    main()