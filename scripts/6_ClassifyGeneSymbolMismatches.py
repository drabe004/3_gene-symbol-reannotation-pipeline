#!/usr/bin/env python3

import argparse
import re
from pathlib import Path

import pandas as pd


GENERIC_EXACT = {
    "",
    "blank",
    "no_match",
    "no match",
    "none",
    "nonefound",
    "none_found",
    "none found",
    "nan",
    "na",
    "n/a",
    "unknown",
    "uncharacterized protein",
    "hypothetical protein",
    "predicted protein",
    "unnamed protein product",
}


def normalize_gene(symbol):
    """Lowercase and remove punctuation."""
    value = str(symbol).lower().strip()
    return re.sub(r"[^a-z0-9]", "", value)


def normalize_format_variant(symbol):
    """
    Collapse capitalization, punctuation, '-like', ' protein',
    and annotation copy suffixes such as _1, _2, and _3.
    """
    value = str(symbol).lower().strip()
    value = re.sub(r"\s+protein$", "", value)
    value = re.sub(r"[-_\s]+like$", "", value)
    value = re.sub(r"[_\-.]\d+$", "", value)
    return re.sub(r"[^a-z0-9]", "", value)


def extract_gene_from_filename(filename):
    """
    Extract the current gene symbol from the filename.

    Gene-containing filename:
        ...__plekhg4__ENSDARG..._OG0001368_...

    OG-only filename:
        ...__OG0004537_Dclean_...

    Returns:
        filename_gene, filename_is_og_only
    """
    name = Path(str(filename)).name

    # Check OG-only filenames first.
    og_match = re.search(
        r"__(OG\d+)(?:_|$)",
        name,
        flags=re.IGNORECASE,
    )

    if og_match:
        return og_match.group(1), True

    # Otherwise, extract the value surrounded by double underscores.
    gene_match = re.search(r"__([^_]+)__", name)

    if gene_match:
        return gene_match.group(1).strip(), False

    return "", False


def is_identifier(symbol):
    """Identify database or assembly IDs rather than usable gene symbols."""
    value = str(symbol).strip()

    patterns = [
        # Zebrafish clone or annotation identifiers
        r"^si:.+$",
        r"^zgc:\d+$",
        r"^sb:cb\d+$",
        r"^zmp:\d+$",

        # NCBI and Ensembl identifiers
        r"^LOC\d+$",
        r"^ENS[A-Z0-9]*G\d+(?:\.\d+)?$",

        # Assembly-specific identifiers
        r"^[A-Z0-9]+_G\d+$",
        r"^CSTEINMANNI_LOCUS\d+$",
        r"^Baya_\d+$",
        r"^DNTS_\d+$",
        r"^KOW\d*_\d+$",
        r"^DPX\d*_\d+$",
        r"^LDENG_\d+$",
        r"^OJAV_G\d+$",
        r"^AALO_G\d+$",
        r"^AMELA_G\d+$",
        r"^PDJAM_G\d+$",
        r"^PGIGA_G\d+$",
        r"^H4Q32_\d+$",
        r"^DAT\d*_\d+$",
        r"^G\d+_\d+$",
        r"^G4P62_\d+$",
        r"^FQN\d*_\d+$",
        r"^D\d+_\d+G\d+$",
        r"^E\d+_[A-Za-z]+\d+$",
        r"^fugu_\d+$",
        r"^AMEX_G\d+$",
    ]

    return any(
        re.fullmatch(pattern, value, flags=re.IGNORECASE)
        for pattern in patterns
    )


def is_corf_symbol(symbol):
    """
    Identify generic chromosome/linkage-group open-reading-frame names.
    """
    value = normalize_gene(symbol)

    patterns = [
        r"^c\d+orf\d+$",
        r"^chr\d*orf\d+$",
        r"^chorf\d+$",
        r"^cnforf\d+$",
        r"^c\d+h\d+orf\d+$",
        r"^cunh\d+orf\d+$",

        # Examples: lg10h11orf54, lg12h2orf42
        r"^lg\d+h\d+orf\d+$",
    ]

    return any(
        re.fullmatch(pattern, value)
        for pattern in patterns
    )


def is_generic(symbol):
    """Return True for generic annotations or database identifiers."""
    value = str(symbol).strip()
    lower = value.lower()

    if lower in GENERIC_EXACT:
        return True

    generic_phrases = [
        "hypothetical protein",
        "uncharacterized protein",
        "predicted protein",
        "unnamed protein",
        "unknown protein",
        "putative protein",
    ]

    return (
        any(phrase in lower for phrase in generic_phrases)
        or is_identifier(value)
        or is_corf_symbol(value)
    )


def is_usable_filename_symbol(symbol):
    """
    Determine whether a non-OG filename contains a symbol worth retaining.

    This is used when no annotation-based gene symbol was recovered but the
    filename already contains a non-generic gene symbol.
    """
    value = str(symbol).strip()

    if not value:
        return False

    if re.fullmatch(r"OG\d+", value, flags=re.IGNORECASE):
        return False

    return not is_generic(value)


def get_symbol_columns(df):
    """Find symb1, symb2, symb3, etc."""
    columns = [
        column
        for column in df.columns
        if re.fullmatch(r"symb\d+", column)
    ]

    return sorted(
        columns,
        key=lambda column: int(
            re.search(r"\d+", column).group()
        ),
    )


def safe_float(value):
    """Convert a value to float, returning zero if conversion fails."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def collect_annotations(row, symbol_columns):
    """Collect gene symbols and their percentages from one row."""
    annotations = []

    for symbol_column in symbol_columns:
        rank = int(
            re.search(r"\d+", symbol_column).group()
        )
        percent_column = f"%symbol{rank}"

        symbol = str(
            row.get(symbol_column, "")
        ).strip()

        if not symbol:
            continue

        annotations.append(
            {
                "rank": rank,
                "symbol": symbol,
                "percentage": safe_float(
                    row.get(percent_column, 0)
                ),
                "identifier": is_identifier(symbol),
                "generic": is_generic(symbol),
            }
        )

    return annotations


def group_real_candidates(annotations):
    """
    Combine formatting-equivalent real gene symbols.

    Examples grouped together:
        PNMT and pnmt
        PLEKHG4B and plekhg4b
        PLEKHG4B and PLEKHG4B_1
    """
    grouped = {}

    for annotation in annotations:
        if annotation["generic"]:
            continue

        symbol = annotation["symbol"]
        key = normalize_format_variant(symbol)

        if not key:
            continue

        grouped.setdefault(
            key,
            {
                "symbol": symbol,
                "percentage": 0.0,
                "ranks": [],
                "source_symbols": [],
            },
        )

        grouped[key]["percentage"] += annotation["percentage"]
        grouped[key]["ranks"].append(annotation["rank"])
        grouped[key]["source_symbols"].append(symbol)

        current_symbol = grouped[key]["symbol"]

        # Prefer a symbol without an annotation-copy suffix.
        if (
            re.search(r"[_\-.]\d+$", current_symbol)
            and not re.search(r"[_\-.]\d+$", symbol)
        ):
            grouped[key]["symbol"] = symbol

        # Prefer uppercase when names otherwise match.
        elif (
            symbol.upper() == current_symbol.upper()
            and symbol.isupper()
        ):
            grouped[key]["symbol"] = symbol

    candidates = []

    for candidate in grouped.values():
        candidate["rank"] = min(candidate["ranks"])

        candidate["source_symbols"] = ";".join(
            dict.fromkeys(candidate["source_symbols"])
        )

        candidates.append(candidate)

    candidates.sort(
        key=lambda candidate: (
            -candidate["percentage"],
            candidate["rank"],
        )
    )

    return candidates


def find_filename_match(filename_gene, candidates):
    """Find a direct formatting-equivalent match to the filename gene."""
    expected = normalize_format_variant(filename_gene)

    matches = [
        candidate
        for candidate in candidates
        if normalize_format_variant(candidate["symbol"]) == expected
    ]

    if not matches:
        return None

    return max(
        matches,
        key=lambda candidate: candidate["percentage"],
    )


def ohnolog_stem(symbol):
    """
    Return a possible teleost A/B ohnolog stem.

    Examples:
        plekhg4b -> plekhg4
        ptk7a    -> ptk7

    This only flags possible relationships. It does not automatically
    collapse A and B genes into a single gene.
    """
    value = normalize_format_variant(symbol)

    match = re.fullmatch(r"(.+\d)([ab])", value)

    if match:
        return match.group(1)

    return None


def is_possible_ohnolog_match(filename_gene, candidate_gene):
    """
    Detect relationships such as:

        PLEKHG4  versus PLEKHG4B
        PTK7A    versus PTK7B
        PPM1LA   versus PPM1LB
    """
    filename_value = normalize_format_variant(filename_gene)
    candidate_value = normalize_format_variant(candidate_gene)

    if not filename_value or not candidate_value:
        return False

    filename_stem = ohnolog_stem(filename_gene)
    candidate_stem = ohnolog_stem(candidate_gene)

    # Unsuffixed gene versus an A/B version.
    if candidate_stem == filename_value:
        return True

    if filename_stem == candidate_value:
        return True

    # A versus B versions of the same gene family.
    if (
        filename_stem
        and candidate_stem
        and filename_stem == candidate_stem
        and filename_value != candidate_value
    ):
        return True

    return False


def strongest_candidate(candidates):
    """Return the strongest candidate, runner-up support, and margin."""
    if not candidates:
        return None, 0.0, 0.0

    best = candidates[0]

    second_percent = (
        candidates[1]["percentage"]
        if len(candidates) > 1
        else 0.0
    )

    margin = best["percentage"] - second_percent

    return best, second_percent, margin


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Classify gene-symbol mismatches and produce a compact "
            "reannotation key."
        )
    )

    parser.add_argument(
        "-i",
        "--input_csv",
        required=True,
        help=(
            "Mismatch CSV containing Filename, symb1, %symbol1, "
            "symb2, %symbol2, etc."
        ),
    )

    parser.add_argument(
        "-o",
        "--output_dir",
        required=True,
    )

    parser.add_argument(
        "--minimum_match_percent",
        type=float,
        default=10.0,
        help=(
            "Minimum support for accepting the current filename symbol."
        ),
    )

    parser.add_argument(
        "--minimum_candidate_percent",
        type=float,
        default=20.0,
        help=(
            "Minimum support for assigning a symbol to an OG-only file."
        ),
    )

    parser.add_argument(
        "--minimum_candidate_margin",
        type=float,
        default=10.0,
        help=(
            "Required margin over the second candidate for an OG-only "
            "assignment."
        ),
    )

    parser.add_argument(
        "--ohnolog_percent",
        type=float,
        default=20.0,
        help=(
            "Minimum support for flagging a possible A/B ohnolog match."
        ),
    )

    parser.add_argument(
        "--ohnolog_margin",
        type=float,
        default=10.0,
        help=(
            "Required margin for flagging a possible A/B ohnolog match."
        ),
    )

    parser.add_argument(
        "--replacement_percent",
        type=float,
        default=40.0,
        help=(
            "Minimum support for proposing a different gene symbol."
        ),
    )

    parser.add_argument(
        "--replacement_margin",
        type=float,
        default=20.0,
        help=(
            "Required margin for proposing a different gene symbol."
        ),
    )

    args = parser.parse_args()

    input_path = Path(args.input_csv)
    output_dir = Path(args.output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    df = pd.read_csv(
        input_path,
        dtype=str,
    ).fillna("")

    if "Filename" not in df.columns:
        raise ValueError(
            "Input CSV must contain a 'Filename' column"
        )

    symbol_columns = get_symbol_columns(df)

    if not symbol_columns:
        raise ValueError(
            "No symb1, symb2, ... columns were found"
        )

    output_rows = []

    for _, row in df.iterrows():
        output_row = row.to_dict()

        filename_gene, og_only = extract_gene_from_filename(
            row["Filename"]
        )

        annotations = collect_annotations(
            row,
            symbol_columns,
        )

        candidates = group_real_candidates(annotations)

        filename_match = None

        if not og_only:
            filename_match = find_filename_match(
                filename_gene,
                candidates,
            )

        best, second_percent, margin = strongest_candidate(
            candidates
        )

        identifiers = list(
            dict.fromkeys(
                annotation["symbol"]
                for annotation in annotations
                if annotation["identifier"]
            )
        )

        loc_identifiers = list(
            dict.fromkeys(
                annotation["symbol"]
                for annotation in annotations
                if re.fullmatch(
                    r"LOC\d+",
                    annotation["symbol"],
                    flags=re.IGNORECASE,
                )
            )
        )

        generic_annotations = list(
            dict.fromkeys(
                annotation["symbol"]
                for annotation in annotations
                if annotation["generic"]
            )
        )

        output_row.update(
            {
                "filename_symbol": filename_gene,
                "filename_is_og_only": og_only,
                "classification": "",
                "suggested_symbol": "",
                "support_percent": "",
                "second_candidate_percent": second_percent,
                "candidate_margin": margin,
                "candidate_rank": "",
                "candidate_source_symbols": "",
                "reason": "",
                "lookup_identifiers": ";".join(identifiers),
                "loc_identifiers": ";".join(loc_identifiers),
                "generic_annotations": ";".join(
                    generic_annotations
                ),
            }
        )

        def assign(classification, candidate, reason):
            output_row["classification"] = classification
            output_row["suggested_symbol"] = candidate["symbol"]
            output_row["support_percent"] = candidate["percentage"]
            output_row["candidate_rank"] = candidate["rank"]
            output_row["candidate_source_symbols"] = (
                candidate["source_symbols"]
            )
            output_row["reason"] = reason

        # 1. The filename gene is already supported.
        if (
            filename_match is not None
            and filename_match["percentage"]
            >= args.minimum_match_percent
        ):
            output_row["classification"] = "filename_supported"
            output_row["suggested_symbol"] = filename_gene
            output_row["support_percent"] = (
                filename_match["percentage"]
            )
            output_row["candidate_rank"] = filename_match["rank"]
            output_row["candidate_source_symbols"] = (
                filename_match["source_symbols"]
            )
            output_row["reason"] = (
                "The current filename symbol is supported by the "
                "annotation results."
            )

        # 2. The filename gene appears, but only weakly.
        elif filename_match is not None:
            output_row["classification"] = "weak_filename_support"
            output_row["suggested_symbol"] = filename_gene
            output_row["support_percent"] = (
                filename_match["percentage"]
            )
            output_row["candidate_rank"] = filename_match["rank"]
            output_row["candidate_source_symbols"] = (
                filename_match["source_symbols"]
            )
            output_row["reason"] = (
                "The filename symbol appears in the annotations, "
                "but support is below the minimum threshold."
            )

        # 3. An OG-only filename has one strong candidate.
        elif (
            og_only
            and best is not None
            and best["percentage"]
            >= args.minimum_candidate_percent
            and margin >= args.minimum_candidate_margin
        ):
            assign(
                "strong_candidate",
                best,
                (
                    "An OG-only filename has one strongly supported "
                    "candidate."
                ),
            )

        # 4. Possible teleost A/B ohnolog naming difference.
        elif (
            not og_only
            and best is not None
            and is_possible_ohnolog_match(
                filename_gene,
                best["symbol"],
            )
            and best["percentage"] >= args.ohnolog_percent
            and margin >= args.ohnolog_margin
        ):
            assign(
                "possible_ohnolog_match",
                best,
                (
                    "The filename and candidate appear to be related "
                    "A/B teleost ohnolog symbols."
                ),
            )

        # 5. Strong evidence for a genuinely different gene.
        elif (
            not og_only
            and best is not None
            and best["percentage"]
            >= args.replacement_percent
            and margin >= args.replacement_margin
        ):
            assign(
                "possible_gene_replacement",
                best,
                (
                    "A different gene symbol has strong support. "
                    "Manual review is recommended because this may "
                    "represent a paralog or incorrect orthology."
                ),
            )

        # 6. Multiple real candidates without a decisive winner.
        elif len(candidates) >= 2:
            assign(
                "ambiguous_candidates",
                best,
                (
                    "Multiple usable gene symbols are present, but no "
                    "candidate passes the required confidence rules."
                ),
            )

        # 7. One real candidate, but weak evidence.
        elif len(candidates) == 1:
            assign(
                "weak_candidate",
                best,
                (
                    "Only one usable gene symbol is present, but its "
                    "support is below the required threshold."
                ),
            )

        # 8. No annotation-based symbol was found, but the filename
        #    already contains a usable symbol. Keep it as the suggestion
        #    while flagging it for database verification.
        elif (
            identifiers
            and not og_only
            and is_usable_filename_symbol(filename_gene)
        ):
            output_row["classification"] = (
                "database_lookup_suggested"
            )
            output_row["suggested_symbol"] = filename_gene
            output_row["reason"] = (
                "No annotation-based gene symbol was found, but the "
                "filename contains a usable existing symbol. Retain "
                "that symbol unless database lookup indicates otherwise."
            )

        # 9. No usable symbol, but database identifiers are available.
        elif identifiers:
            output_row["classification"] = "database_lookup_needed"
            output_row["reason"] = (
                "No usable gene symbol was found. Database identifiers "
                "are available and should be searched to determine the "
                "gene symbol."
            )

        # 10. Only generic annotations were found.
        elif generic_annotations:
            output_row["classification"] = "generic_only"
            output_row["reason"] = (
                "Only generic or uncharacterized annotations were found."
            )

        # 11. Nothing usable was found.
        else:
            output_row["classification"] = "unresolved"
            output_row["reason"] = (
                "No usable annotation evidence was found."
            )

        output_rows.append(output_row)

    classified = pd.DataFrame(output_rows)

    # Full audit file containing every original and derived column.
    full_output = (
        output_dir / "Full_mismatch_classification.csv"
    )
    classified.to_csv(
        full_output,
        index=False,
    )

    # Compact key for the eventual reannotation script.
    key_columns = [
        "Filename",
        "filename_symbol",
        "filename_is_og_only",
        "classification",
        "suggested_symbol",
        "support_percent",
        "second_candidate_percent",
        "candidate_margin",
        "candidate_rank",
        "candidate_source_symbols",
        "reason",
    ]

    reannotation_key = classified[key_columns]

    key_output = output_dir / "Reannotation_input.csv"
    reannotation_key.to_csv(
        key_output,
        index=False,
    )

    # Separate input containing only rows requiring a true database lookup.
    lookup_columns = [
        "Filename",
        "filename_symbol",
        "filename_is_og_only",
        "classification",
        "suggested_symbol",
        "lookup_identifiers",
        "loc_identifiers",
        "reason",
    ]

    database_lookup = classified[
        classified["classification"]
        == "database_lookup_needed"
    ][lookup_columns]

    lookup_output = output_dir / "Database_lookup_input.csv"
    database_lookup.to_csv(
        lookup_output,
        index=False,
    )

    print(f"Input rows: {len(classified)}")
    print()

    counts = classified["classification"].value_counts()

    classification_order = [
        "filename_supported",
        "weak_filename_support",
        "strong_candidate",
        "possible_ohnolog_match",
        "possible_gene_replacement",
        "ambiguous_candidates",
        "weak_candidate",
        "database_lookup_suggested",
        "database_lookup_needed",
        "generic_only",
        "unresolved",
    ]

    for classification in classification_order:
        print(
            f"{classification:28s} "
            f"{counts.get(classification, 0)}"
        )

    print()
    print(f"Full results:       {full_output}")
    print(f"Reannotation input: {key_output}")
    print(f"Database lookup:    {lookup_output}")


if __name__ == "__main__":
    main()