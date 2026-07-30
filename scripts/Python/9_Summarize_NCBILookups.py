#!/usr/bin/env python3

import argparse
import re
from collections import Counter
from pathlib import Path

import pandas as pd


def clean(value):
    if pd.isna(value):
        return ""
    return str(value).strip()


def split_ids(value):
    value = clean(value)

    if not value:
        return []

    return list(
        dict.fromkeys(
            item.strip()
            for item in value.split(";")
            if item.strip()
        )
    )


def normalize_symbol(symbol):
    """
    Collapse formatting differences without merging teleost a/b genes.
    """
    value = clean(symbol).lower()

    value = re.sub(r"\s+protein$", "", value)
    value = re.sub(r"[-_\s]+like$", "", value)
    value = re.sub(r"[_\-.]\d+$", "", value)

    return re.sub(r"[^a-z0-9]", "", value)


def is_usable_symbol(symbol):
    """
    A usable symbol must not be blank, LOC-only, or generic text.
    """
    value = clean(symbol)

    if not value:
        return False

    if re.fullmatch(r"LOC\d+", value, flags=re.IGNORECASE):
        return False

    generic_values = {
        "unknown",
        "none",
        "nonefound",
        "n/a",
        "na",
        "nan",
        "hypothetical protein",
        "uncharacterized protein",
        "predicted protein",
    }

    return value.lower() not in generic_values


def is_uncharacterized(row):
    """
    Count records that remain unresolved/uncharacterized.

    This includes:
      - LOC-only returned symbols
      - descriptions containing 'uncharacterized'
      - descriptions containing 'hypothetical protein'
      - blank returned symbols
    """
    symbol = clean(row.get("returned_symbol", ""))
    description = clean(
        row.get("returned_description", "")
    ).lower()

    if not symbol:
        return True

    if re.fullmatch(
        r"LOC\d+",
        symbol,
        flags=re.IGNORECASE,
    ):
        return True

    unresolved_phrases = [
        "uncharacterized",
        "hypothetical protein",
        "unknown protein",
        "unnamed protein",
    ]

    return any(
        phrase in description
        for phrase in unresolved_phrases
    )


def choose_display_symbol(symbols):
    """
    Choose a representative spelling from equivalent symbols.
    Prefer uppercase symbols when available.
    """
    symbols = list(dict.fromkeys(symbols))

    uppercase = [
        symbol
        for symbol in symbols
        if symbol.isupper()
    ]

    if uppercase:
        return uppercase[0]

    return symbols[0] if symbols else ""


def summarize_file(input_row, lookup_group):
    filename = clean(input_row["Filename"])

    expected_ids = split_ids(
        input_row.get("loc_identifiers", "")
    )

    total_expected = len(expected_ids)

    if lookup_group.empty:
        return {
            "Filename": filename,
            "filename_symbol": clean(
                input_row.get("filename_symbol", "")
            ),
            "total_loc_identifiers": total_expected,
            "lookup_rows": 0,
            "resolved_count": 0,
            "usable_symbol_count": 0,
            "uncharacterized_count": 0,
            "uncharacterized_percent": 0.0,
            "no_result_count": total_expected,
            "top_symbol": "",
            "top_symbol_count": 0,
            "top_symbol_percent_all": 0.0,
            "top_symbol_percent_usable": 0.0,
            "second_symbol": "",
            "second_symbol_count": 0,
            "second_symbol_percent_all": 0.0,
            "symbol_margin_percent": 0.0,
            "all_symbol_results": "",
            "all_description_results": "",
            "summary_classification": "no_lookup_rows",
        }

    resolved = lookup_group[
        lookup_group["lookup_status"] == "resolved"
    ].copy()

    resolved_count = len(resolved)

    uncharacterized_count = int(
        resolved.apply(
            is_uncharacterized,
            axis=1,
        ).sum()
    )

    if resolved_count:
        uncharacterized_percent = (
            uncharacterized_count
            / resolved_count
            * 100
        )
    else:
        uncharacterized_percent = 0.0

    # Group formatting-equivalent usable symbols.
    symbol_groups = {}

    for symbol in resolved["returned_symbol"]:
        symbol = clean(symbol)

        if not is_usable_symbol(symbol):
            continue

        key = normalize_symbol(symbol)

        if not key:
            continue

        symbol_groups.setdefault(
            key,
            [],
        ).append(symbol)

    symbol_counts = Counter(
        {
            key: len(symbols)
            for key, symbols in symbol_groups.items()
        }
    )

    ranked_symbols = symbol_counts.most_common()

    usable_symbol_count = sum(symbol_counts.values())

    top_symbol = ""
    top_count = 0
    top_percent_all = 0.0
    top_percent_usable = 0.0

    second_symbol = ""
    second_count = 0
    second_percent_all = 0.0

    if ranked_symbols:
        top_key, top_count = ranked_symbols[0]

        top_symbol = choose_display_symbol(
            symbol_groups[top_key]
        )

        if resolved_count:
            top_percent_all = (
                top_count
                / resolved_count
                * 100
            )

        if usable_symbol_count:
            top_percent_usable = (
                top_count
                / usable_symbol_count
                * 100
            )

    if len(ranked_symbols) > 1:
        second_key, second_count = ranked_symbols[1]

        second_symbol = choose_display_symbol(
            symbol_groups[second_key]
        )

        if resolved_count:
            second_percent_all = (
                second_count
                / resolved_count
                * 100
            )

    symbol_margin = (
        top_percent_all
        - second_percent_all
    )

    symbol_summary_parts = []

    for key, count in ranked_symbols:
        display_symbol = choose_display_symbol(
            symbol_groups[key]
        )

        percent_all = (
            count / resolved_count * 100
            if resolved_count
            else 0.0
        )

        percent_usable = (
            count / usable_symbol_count * 100
            if usable_symbol_count
            else 0.0
        )

        symbol_summary_parts.append(
            f"{display_symbol}:"
            f"{count}:"
            f"{percent_all:.2f}%_all:"
            f"{percent_usable:.2f}%_usable"
        )

    all_symbol_results = ";".join(
        symbol_summary_parts
    )

    # Also summarize full NCBI descriptions.
    descriptions = [
        clean(description)
        for description
        in resolved["returned_description"]
        if clean(description)
    ]

    description_counts = Counter(descriptions)

    description_summary = ";".join(
        f"{description}:{count}:"
        f"{(count / resolved_count * 100):.2f}%"
        for description, count
        in description_counts.most_common()
    ) if resolved_count else ""

    if resolved_count == 0:
        summary_classification = "no_ncbi_results"

    elif not ranked_symbols:
        summary_classification = (
            "uncharacterized_only"
        )

    elif (
        top_percent_all >= 50
        and symbol_margin >= 20
    ):
        summary_classification = (
            "strong_symbol_consensus"
        )

    elif (
        top_percent_all >= 30
        and symbol_margin >= 10
    ):
        summary_classification = (
            "moderate_symbol_consensus"
        )

    else:
        summary_classification = (
            "ambiguous_symbol_results"
        )

    return {
        "Filename": filename,
        "filename_symbol": clean(
            input_row.get("filename_symbol", "")
        ),
        "total_loc_identifiers": total_expected,
        "lookup_rows": len(lookup_group),
        "resolved_count": resolved_count,
        "usable_symbol_count": usable_symbol_count,
        "uncharacterized_count": (
            uncharacterized_count
        ),
        "uncharacterized_percent": round(
            uncharacterized_percent,
            2,
        ),
        "no_result_count": max(
            total_expected - resolved_count,
            0,
        ),
        "top_symbol": top_symbol,
        "top_symbol_count": top_count,
        "top_symbol_percent_all": round(
            top_percent_all,
            2,
        ),
        "top_symbol_percent_usable": round(
            top_percent_usable,
            2,
        ),
        "second_symbol": second_symbol,
        "second_symbol_count": second_count,
        "second_symbol_percent_all": round(
            second_percent_all,
            2,
        ),
        "symbol_margin_percent": round(
            symbol_margin,
            2,
        ),
        "all_symbol_results": all_symbol_results,
        "all_description_results": (
            description_summary
        ),
        "summary_classification": (
            summary_classification
        ),
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Collapse NCBI identifier results back to "
            "one row per original database-lookup row."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Original Database_lookup_input.csv",
    )

    parser.add_argument(
        "--results",
        required=True,
        help="NCBI_identifier_results.csv",
    )

    parser.add_argument(
        "--output",
        default="NCBI_collapsed_summary.csv",
    )

    args = parser.parse_args()

    original = pd.read_csv(
        args.input,
        dtype=str,
    ).fillna("")

    results = pd.read_csv(
        args.results,
        dtype=str,
    ).fillna("")

    required_original = {
        "Filename",
        "loc_identifiers",
    }

    required_results = {
        "Filename",
        "returned_symbol",
        "returned_description",
        "lookup_status",
    }

    missing_original = (
        required_original
        - set(original.columns)
    )

    missing_results = (
        required_results
        - set(results.columns)
    )

    if missing_original:
        raise ValueError(
            "Original input is missing: "
            + ", ".join(sorted(missing_original))
        )

    if missing_results:
        raise ValueError(
            "Identifier results are missing: "
            + ", ".join(sorted(missing_results))
        )

    summary_rows = []

    for _, input_row in original.iterrows():
        filename = clean(input_row["Filename"])

        lookup_group = results[
            results["Filename"] == filename
        ].copy()

        summary_rows.append(
            summarize_file(
                input_row,
                lookup_group,
            )
        )

    summary = pd.DataFrame(summary_rows)

    output_path = Path(args.output)

    summary.to_csv(
        output_path,
        index=False,
    )

    print(f"Original input rows: {len(original)}")
    print(f"Summary output rows: {len(summary)}")
    print(
        "Rows with lookup results: "
        f"{(summary['lookup_rows'] > 0).sum()}"
    )
    print(
        "Rows without lookup results: "
        f"{(summary['lookup_rows'] == 0).sum()}"
    )
    print()
    print(summary["summary_classification"].value_counts())
    print()
    print(f"Output: {output_path}")


if __name__ == "__main__":
    main()