#!/usr/bin/env python3

"""
Look up LOC identifiers in NCBI Gene and calculate a consensus gene symbol
for each orthogroup/file.

Input requirements
------------------
The input CSV should contain:

    Filename
    filename_symbol
    filename_is_og_only
    classification
    suggested_symbol
    lookup_identifiers
    loc_identifiers
    reason

Only loc_identifiers is strictly required for NCBI searches, but the other
columns are preserved when available.

Outputs
-------
1. NCBI_identifier_results.csv
   One row for every LOC identifier searched.

2. NCBI_consensus_results.csv
   One row per input file/orthogroup, with symbol and description consensus.

3. Final_replace_list.csv
   Compact replacement key containing strong and moderate NCBI consensus calls.

4. NCBI_lookup_cache.csv
   Persistent cache used to resume interrupted runs.
"""

import argparse
import re
import time
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
from Bio import Entrez


TOOL_NAME = "orthogroup_gene_symbol_lookup"

GENERIC_SYMBOLS = {
    "",
    "none",
    "nonefound",
    "unknown",
    "na",
    "n/a",
    "nan",
    "hypothetical protein",
    "uncharacterized protein",
    "predicted protein",
    "unnamed protein product",
}


def clean_text(value: Any) -> str:
    """Convert a value to a clean string."""
    if value is None:
        return ""

    return str(value).strip()


def split_identifiers(value: Any) -> list[str]:
    """Split a semicolon-delimited identifier field."""
    text = clean_text(value)

    if not text:
        return []

    identifiers = [
        item.strip()
        for item in text.split(";")
        if item.strip()
    ]

    return list(dict.fromkeys(identifiers))


def normalize_symbol(symbol: Any) -> str:
    """
    Normalize only formatting differences.

    This intentionally does NOT collapse teleost a/b suffixes.

    Examples grouped together:
        PNMT and pnmt
        PLEKHG4B and plekhg4b
        ABC1-like and ABC1
        ABC1_1 and ABC1
    """
    value = clean_text(symbol).lower()

    value = re.sub(r"\s+protein$", "", value)
    value = re.sub(r"[-_\s]+like$", "", value)
    value = re.sub(r"[_\-.]\d+$", "", value)

    return re.sub(r"[^a-z0-9]", "", value)


def normalize_description(description: Any) -> str:
    """Normalize descriptions for consensus counting."""
    value = clean_text(description).lower()

    value = re.sub(r"\s+", " ", value)
    value = re.sub(r"\s*\[[^\]]+\]\s*$", "", value)

    return value.strip()


def is_loc_symbol(symbol: Any) -> bool:
    """Return True when a returned symbol is still only a LOC identifier."""
    return bool(
        re.fullmatch(
            r"LOC\d+",
            clean_text(symbol),
            flags=re.IGNORECASE,
        )
    )


def is_generic_symbol(symbol: Any) -> bool:
    """Determine whether a returned value is unsuitable as a gene symbol."""
    value = clean_text(symbol)
    lower = value.lower()

    if lower in GENERIC_SYMBOLS:
        return True

    if not value:
        return True

    if is_loc_symbol(value):
        return True

    generic_phrases = [
        "hypothetical protein",
        "uncharacterized protein",
        "predicted protein",
        "unnamed protein",
        "unknown protein",
        "putative protein",
    ]

    return any(
        phrase in lower
        for phrase in generic_phrases
    )


def is_generic_description(description: Any) -> bool:
    """Determine whether an NCBI description is informative."""
    value = normalize_description(description)

    if not value:
        return True

    generic_phrases = [
        "hypothetical protein",
        "uncharacterized",
        "predicted protein",
        "unnamed protein",
        "unknown protein",
        "putative protein",
    ]

    return any(
        phrase in value
        for phrase in generic_phrases
    )


def preferred_symbol(symbols: list[str]) -> str:
    """
    Choose a representative spelling for formatting-equivalent symbols.

    Preference:
      1. Non-LOC symbol
      2. All-uppercase symbol
      3. First observed symbol
    """
    usable = [
        symbol
        for symbol in symbols
        if symbol and not is_loc_symbol(symbol)
    ]

    if not usable:
        return symbols[0] if symbols else ""

    uppercase = [
        symbol
        for symbol in usable
        if symbol.isupper()
    ]

    if uppercase:
        return uppercase[0]

    return usable[0]


def safe_entrez_read(handle) -> Any:
    """Read an Entrez response and always close the handle."""
    try:
        return Entrez.read(handle)
    finally:
        handle.close()


def query_ncbi_gene(
    identifier: str,
    delay: float,
    retries: int,
) -> dict[str, Any]:
    """
    Search an identifier in NCBI Gene and return the best matching record.

    Search order:
      1. Exact identifier query
      2. General Gene database query

    If multiple records are returned, prefer one whose current symbol,
    aliases, or description contains the queried identifier.
    """
    result = {
        "query_identifier": identifier,
        "ncbi_gene_id": "",
        "returned_symbol": "",
        "returned_description": "",
        "organism": "",
        "other_aliases": "",
        "other_designations": "",
        "lookup_status": "",
        "error_message": "",
    }

    search_terms = [
        f'"{identifier}"[All Fields]',
        identifier,
    ]

    gene_ids: list[str] = []

    for search_term in search_terms:
        for attempt in range(1, retries + 1):
            try:
                handle = Entrez.esearch(
                    db="gene",
                    term=search_term,
                    retmax=20,
                )

                search_result = safe_entrez_read(handle)
                gene_ids = list(search_result.get("IdList", []))

                time.sleep(delay)
                break

            except Exception as error:
                if attempt == retries:
                    result["lookup_status"] = "search_error"
                    result["error_message"] = str(error)
                    return result

                time.sleep(delay * attempt * 2)

        if gene_ids:
            break

    if not gene_ids:
        result["lookup_status"] = "not_found"
        return result

    for attempt in range(1, retries + 1):
        try:
            handle = Entrez.esummary(
                db="gene",
                id=",".join(gene_ids),
                retmode="xml",
            )

            summary_result = safe_entrez_read(handle)
            time.sleep(delay)
            break

        except Exception as error:
            if attempt == retries:
                result["lookup_status"] = "summary_error"
                result["error_message"] = str(error)
                return result

            time.sleep(delay * attempt * 2)
    else:
        result["lookup_status"] = "summary_error"
        return result

    summaries = extract_summary_records(summary_result)

    if not summaries:
        result["lookup_status"] = "summary_empty"
        return result

    best_record = select_best_record(
        identifier=identifier,
        records=summaries,
    )

    result.update(best_record)
    result["lookup_status"] = "resolved"

    return result


def extract_summary_records(summary_result: Any) -> list[dict[str, str]]:
    """
    Convert different Biopython ESummary response structures into records.
    """
    records: list[dict[str, str]] = []

    document_summaries = None

    if isinstance(summary_result, dict):
        document_summaries = summary_result.get("DocumentSummarySet")

        if isinstance(document_summaries, dict):
            document_summaries = document_summaries.get(
                "DocumentSummary",
                [],
            )

    if document_summaries is None and isinstance(summary_result, list):
        document_summaries = summary_result

    if document_summaries is None:
        document_summaries = []

    for record in document_summaries:
        if not isinstance(record, dict):
            continue

        organism_data = record.get("Organism", {})
        organism = ""

        if isinstance(organism_data, dict):
            organism = clean_text(
                organism_data.get("ScientificName", "")
            )
        else:
            organism = clean_text(organism_data)

        gene_id = clean_text(
            record.get("uid", "")
            or record.get("Id", "")
            or record.attributes.get("uid", "")
            if hasattr(record, "attributes")
            else ""
        )

        records.append(
            {
                "ncbi_gene_id": gene_id,
                "returned_symbol": clean_text(
                    record.get("Name", "")
                ),
                "returned_description": clean_text(
                    record.get("Description", "")
                ),
                "organism": organism,
                "other_aliases": clean_text(
                    record.get("OtherAliases", "")
                ),
                "other_designations": clean_text(
                    record.get("OtherDesignations", "")
                ),
            }
        )

    return records


def select_best_record(
    identifier: str,
    records: list[dict[str, str]],
) -> dict[str, str]:
    """
    Choose the NCBI record that best matches the queried identifier.
    """
    target = identifier.lower()

    def record_score(record: dict[str, str]) -> tuple[int, int]:
        symbol = record["returned_symbol"].lower()
        aliases = record["other_aliases"].lower()
        designations = record["other_designations"].lower()
        description = record["returned_description"].lower()

        score = 0

        if symbol == target:
            score += 100

        if target in {
            alias.strip().lower()
            for alias in aliases.split(",")
        }:
            score += 80

        if target in aliases:
            score += 40

        if target in designations:
            score += 20

        if target in description:
            score += 10

        # Prefer records with an actual symbol over a LOC placeholder.
        non_loc_bonus = (
            1
            if not is_loc_symbol(record["returned_symbol"])
            else 0
        )

        return score, non_loc_bonus

    return max(records, key=record_score)


def load_cache(cache_path: Path) -> dict[str, dict[str, Any]]:
    """Load previous lookup results keyed by query identifier."""
    if not cache_path.exists():
        return {}

    cache_df = pd.read_csv(
        cache_path,
        dtype=str,
    ).fillna("")

    if "query_identifier" not in cache_df.columns:
        return {}

    return {
        row["query_identifier"]: row.to_dict()
        for _, row in cache_df.iterrows()
    }


def save_cache(
    cache: dict[str, dict[str, Any]],
    cache_path: Path,
) -> None:
    """Write the complete lookup cache."""
    cache_df = pd.DataFrame(cache.values())

    if not cache_df.empty:
        cache_df = cache_df.sort_values(
            by="query_identifier"
        )

    cache_df.to_csv(
        cache_path,
        index=False,
    )


def calculate_consensus(
    group: pd.DataFrame,
    strong_percent: float,
    strong_margin: float,
    moderate_percent: float,
    moderate_margin: float,
) -> dict[str, Any]:
    """Calculate symbol and description consensus for one input row."""
    total_identifiers = len(group)

    resolved = group[
        group["lookup_status"] == "resolved"
    ].copy()

    resolved_count = len(resolved)

    usable_symbols = resolved[
        ~resolved["returned_symbol"].apply(is_generic_symbol)
    ].copy()

    symbol_groups: dict[str, list[str]] = {}

    for symbol in usable_symbols["returned_symbol"]:
        key = normalize_symbol(symbol)

        if not key:
            continue

        symbol_groups.setdefault(key, []).append(symbol)

    symbol_counts = Counter(
        {
            key: len(values)
            for key, values in symbol_groups.items()
        }
    )

    ranked_symbols = symbol_counts.most_common()

    top_symbol = ""
    top_count = 0
    top_percent = 0.0

    second_symbol = ""
    second_count = 0
    second_percent = 0.0

    if ranked_symbols:
        top_key, top_count = ranked_symbols[0]
        top_symbol = preferred_symbol(
            symbol_groups[top_key]
        )

        if resolved_count:
            top_percent = (
                top_count / resolved_count
            ) * 100

    if len(ranked_symbols) > 1:
        second_key, second_count = ranked_symbols[1]
        second_symbol = preferred_symbol(
            symbol_groups[second_key]
        )

        if resolved_count:
            second_percent = (
                second_count / resolved_count
            ) * 100

    symbol_margin = top_percent - second_percent

    descriptions = resolved[
        ~resolved["returned_description"].apply(
            is_generic_description
        )
    ]["returned_description"].tolist()

    description_groups: dict[str, list[str]] = {}

    for description in descriptions:
        key = normalize_description(description)

        if not key:
            continue

        description_groups.setdefault(
            key,
            [],
        ).append(description)

    description_counts = Counter(
        {
            key: len(values)
            for key, values in description_groups.items()
        }
    )

    ranked_descriptions = description_counts.most_common()

    top_description = ""
    top_description_count = 0
    top_description_percent = 0.0

    if ranked_descriptions:
        description_key, top_description_count = (
            ranked_descriptions[0]
        )

        top_description = description_groups[
            description_key
        ][0]

        if resolved_count:
            top_description_percent = (
                top_description_count / resolved_count
            ) * 100

    if resolved_count == 0:
        classification = "no_ncbi_results"

    elif not ranked_symbols:
        if ranked_descriptions:
            classification = "description_only"
        else:
            classification = "generic_ncbi_results"

    elif (
        top_percent >= strong_percent
        and symbol_margin >= strong_margin
    ):
        classification = "strong_ncbi_consensus"

    elif (
        top_percent >= moderate_percent
        and symbol_margin >= moderate_margin
    ):
        classification = "moderate_ncbi_consensus"

    else:
        classification = "ambiguous_ncbi_results"

    symbol_vote_summary = ";".join(
        (
            f"{preferred_symbol(symbol_groups[key])}:"
            f"{count}:"
            f"{(count / resolved_count * 100):.2f}"
        )
        for key, count in ranked_symbols
    ) if resolved_count else ""

    return {
        "total_loc_identifiers": total_identifiers,
        "resolved_loc_identifiers": resolved_count,
        "unresolved_loc_identifiers": (
            total_identifiers - resolved_count
        ),
        "usable_symbol_results": len(usable_symbols),
        "top_symbol": top_symbol,
        "top_symbol_count": top_count,
        "top_symbol_percent": round(top_percent, 2),
        "second_symbol": second_symbol,
        "second_symbol_count": second_count,
        "second_symbol_percent": round(second_percent, 2),
        "symbol_margin": round(symbol_margin, 2),
        "symbol_vote_summary": symbol_vote_summary,
        "top_description": top_description,
        "top_description_count": top_description_count,
        "top_description_percent": round(
            top_description_percent,
            2,
        ),
        "ncbi_consensus_classification": classification,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Search LOC identifiers in NCBI Gene and calculate "
            "orthogroup-level gene-symbol consensus."
        )
    )

    parser.add_argument(
        "-i",
        "--input_csv",
        required=True,
        help="Database_lookup_input.csv",
    )

    parser.add_argument(
        "-o",
        "--output_dir",
        required=True,
    )

    parser.add_argument(
        "--email",
        required=True,
        help="Email address supplied to NCBI E-utilities.",
    )

    parser.add_argument(
        "--api_key",
        default="",
        help=(
            "Optional NCBI API key. It can also be supplied through "
            "the NCBI_API_KEY environment variable before running."
        ),
    )

    parser.add_argument(
        "--strong_percent",
        type=float,
        default=50.0,
    )

    parser.add_argument(
        "--strong_margin",
        type=float,
        default=20.0,
    )

    parser.add_argument(
        "--moderate_percent",
        type=float,
        default=30.0,
    )

    parser.add_argument(
        "--moderate_margin",
        type=float,
        default=10.0,
    )

    parser.add_argument(
        "--retries",
        type=int,
        default=3,
    )

    parser.add_argument(
        "--save_every",
        type=int,
        default=25,
        help="Save the cache after this many new lookups.",
    )

    parser.add_argument(
        "--retry_failed",
        action="store_true",
        help=(
            "Retry identifiers previously cached as errors or not found."
        ),
    )

    args = parser.parse_args()

    input_path = Path(args.input_csv)
    output_dir = Path(args.output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    Entrez.email = args.email
    Entrez.tool = TOOL_NAME

    if args.api_key:
        Entrez.api_key = args.api_key

    # Stay below NCBI limits.
    delay = 0.11 if args.api_key else 0.40

    df = pd.read_csv(
        input_path,
        dtype=str,
    ).fillna("")

    required_columns = {
        "Filename",
        "loc_identifiers",
    }

    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise ValueError(
            "Input CSV is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    cache_path = output_dir / "NCBI_lookup_cache.csv"
    cache = load_cache(cache_path)

    identifier_rows: list[dict[str, Any]] = []
    new_lookup_count = 0

    total_rows = len(df)

    for row_number, (_, input_row) in enumerate(
        df.iterrows(),
        start=1,
    ):
        filename = clean_text(input_row.get("Filename", ""))
        filename_symbol = clean_text(
            input_row.get("filename_symbol", "")
        )

        identifiers = split_identifiers(
            input_row.get("loc_identifiers", "")
        )

        print(
            f"[{row_number}/{total_rows}] "
            f"{filename_symbol or filename}: "
            f"{len(identifiers)} LOC identifiers"
        )

        for identifier in identifiers:
            cached = cache.get(identifier)

            retry_statuses = {
                "search_error",
                "summary_error",
                "summary_empty",
                "not_found",
            }

            use_cache = (
                cached is not None
                and not (
                    args.retry_failed
                    and cached.get("lookup_status")
                    in retry_statuses
                )
            )

            if use_cache:
                lookup = cached.copy()
            else:
                print(f"  Searching {identifier}")

                lookup = query_ncbi_gene(
                    identifier=identifier,
                    delay=delay,
                    retries=args.retries,
                )

                cache[identifier] = lookup
                new_lookup_count += 1

                if (
                    new_lookup_count % args.save_every
                    == 0
                ):
                    save_cache(
                        cache,
                        cache_path,
                    )

            output_record = input_row.to_dict()
            output_record.update(lookup)

            identifier_rows.append(output_record)

    save_cache(
        cache,
        cache_path,
    )

    identifier_results = pd.DataFrame(identifier_rows)

    identifier_output = (
        output_dir / "NCBI_identifier_results.csv"
    )

    identifier_results.to_csv(
        identifier_output,
        index=False,
    )

    consensus_rows: list[dict[str, Any]] = []

    for _, input_row in df.iterrows():
        filename = clean_text(input_row["Filename"])

        group = identifier_results[
            identifier_results["Filename"] == filename
        ].copy()

        consensus = calculate_consensus(
            group=group,
            strong_percent=args.strong_percent,
            strong_margin=args.strong_margin,
            moderate_percent=args.moderate_percent,
            moderate_margin=args.moderate_margin,
        )

        consensus_row = input_row.to_dict()
        consensus_row.update(consensus)

        consensus_rows.append(consensus_row)

    consensus_results = pd.DataFrame(consensus_rows)

    consensus_output = (
        output_dir / "NCBI_consensus_results.csv"
    )

    consensus_results.to_csv(
        consensus_output,
        index=False,
    )

    replaceable_classes = {
        "strong_ncbi_consensus",
        "moderate_ncbi_consensus",
    }

    replacements = consensus_results[
        consensus_results[
            "ncbi_consensus_classification"
        ].isin(replaceable_classes)
        & consensus_results["top_symbol"].ne("")
    ].copy()

    replacements["old_symbol"] = replacements[
        "filename_symbol"
    ]

    replacements["new_symbol"] = replacements[
        "top_symbol"
    ]

    replacement_columns = [
        "Filename",
        "old_symbol",
        "new_symbol",
        "ncbi_consensus_classification",
        "top_symbol_percent",
        "top_symbol_count",
        "resolved_loc_identifiers",
        "total_loc_identifiers",
        "second_symbol",
        "second_symbol_percent",
        "symbol_margin",
        "top_description",
        "symbol_vote_summary",
    ]

    final_replace_list = replacements[
        replacement_columns
    ]

    replace_output = (
        output_dir / "Final_replace_list.csv"
    )

    final_replace_list.to_csv(
        replace_output,
        index=False,
    )

    counts = consensus_results[
        "ncbi_consensus_classification"
    ].value_counts()

    print()
    print("NCBI consensus summary")
    print("----------------------")

    classification_order = [
        "strong_ncbi_consensus",
        "moderate_ncbi_consensus",
        "ambiguous_ncbi_results",
        "description_only",
        "generic_ncbi_results",
        "no_ncbi_results",
    ]

    for classification in classification_order:
        print(
            f"{classification:28s} "
            f"{counts.get(classification, 0)}"
        )

    print()
    print(f"Identifier results: {identifier_output}")
    print(f"Consensus results:  {consensus_output}")
    print(f"Replacement list:   {replace_output}")
    print(f"Lookup cache:       {cache_path}")


if __name__ == "__main__":
    main()