#!/usr/bin/env python3

import argparse
import re
import pandas as pd


def normalize_gene(value):
    """
    Normalize a gene symbol for comparison.

    Examples:
        zgc:92594         -> zgc92594
        si:ch211-191a24.4 -> sich211191a244
        l(2)tid           -> l2tid
        tapbp.1           -> tapbp1
    """
    value = str(value).lower().strip()
    return re.sub(r"[^a-z0-9_]", "", value)


def extract_gene_from_filename(filename):
    """
    Extract the gene symbol between the first and second '__'
    delimiters in the filename.
    """
    parts = str(filename).split("__")

    if len(parts) < 2:
        return ""

    return parts[1]


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Split rows into matches and mismatches by comparing the gene "
            "symbol in Filename with symb1 after normalization."
        )
    )

    parser.add_argument(
        "-i",
        "--input_csv",
        required=True,
        help="Input gene-symbol summary CSV"
    )

    parser.add_argument(
        "-m",
        "--matches_out",
        required=True,
        help="Output CSV containing matches"
    )

    parser.add_argument(
        "-x",
        "--mismatches_out",
        required=True,
        help="Output CSV containing mismatches"
    )

    args = parser.parse_args()

    df = pd.read_csv(args.input_csv, dtype=str).fillna("")

    required_columns = {"Filename", "symb1"}
    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise ValueError(
            "Input CSV is missing required column(s): "
            + ", ".join(sorted(missing_columns))
        )

    # Extract the unmodified gene symbol from the filename
    df["parsed_gene"] = df["Filename"].apply(extract_gene_from_filename)

    # Normalize both sides using exactly the same rules
    df["parsed_gene_norm"] = df["parsed_gene"].apply(normalize_gene)
    df["symb1_norm"] = df["symb1"].apply(normalize_gene)

    # Split matches and mismatches
    matches = df[df["parsed_gene_norm"] == df["symb1_norm"]].copy()
    mismatches = df[df["parsed_gene_norm"] != df["symb1_norm"]].copy()

    # Write outputs
    matches.to_csv(args.matches_out, index=False)
    mismatches.to_csv(args.mismatches_out, index=False)

    print(f"Input rows: {len(df)}")
    print(f"Matches: {len(matches)}")
    print(f"Mismatches: {len(mismatches)}")
    print(f"Total written: {len(matches) + len(mismatches)}")


if __name__ == "__main__":
    main()