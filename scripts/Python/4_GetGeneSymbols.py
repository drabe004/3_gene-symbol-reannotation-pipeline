#!/usr/bin/env python3

import os
import re
import argparse
import pandas as pd


def parse_gtf_attributes(attr_string):
    attrs = {}
    for key, val in re.findall(r'(\S+)\s+"([^"]*)"', attr_string):
        attrs[key] = val
    return attrs


def strip_version(x):
    return re.sub(r"\.\d+$", "", x.strip())


def lookup_ncbi_gtf(gtf_path, query_id):
    genes = set()
    query_id = query_id.strip()

    with open(gtf_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if query_id not in line:
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            attrs = parse_gtf_attributes(parts[8])

            gene = attrs.get("gene", "").strip()
            gene_id = attrs.get("gene_id", "").strip()

            if gene:
                genes.add(gene)
            elif gene_id:
                genes.add(gene_id)

    return sorted(genes)


def lookup_ensembl_gtf(gtf_path, query_id):
    hits = set()
    query_base = strip_version(query_id)

    with open(gtf_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if query_base not in line:
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            attrs = parse_gtf_attributes(parts[8])

            gene_name = attrs.get("gene_name", "").strip()
            gene_id = attrs.get("gene_id", "").strip()

            if gene_name:
                hits.add(gene_name)
            elif gene_id:
                hits.add(strip_version(gene_id))

    return sorted(hits)


def lookup_inhouse_txt(txt_path, protein_id):
    transcript_id = protein_id.strip()
    base_id = re.sub(r"-T\d+$", "", transcript_id)

    hits = set()

    with open(txt_path, "r", encoding="utf-8", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col_index = {name: i for i, name in enumerate(header)}

        required = ["GeneID", "TranscriptID"]
        if not all(c in col_index for c in required):
            return []

        name_idx = col_index.get("Name", None)
        product_idx = col_index.get("Product", None)

        max_idx = max(
            col_index["GeneID"],
            col_index["TranscriptID"],
            *( [name_idx] if name_idx is not None else [] ),
            *( [product_idx] if product_idx is not None else [] )
        )

        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max_idx:
                continue

            gene_id = parts[col_index["GeneID"]].strip()
            tx_id = parts[col_index["TranscriptID"]].strip()
            name = parts[name_idx].strip() if name_idx is not None else ""
            product = parts[product_idx].strip() if product_idx is not None else ""

            if tx_id == transcript_id or gene_id == base_id:
                if name:
                    hits.add(name)
                elif product:
                    hits.add(product)

    return sorted(hits)

def get_gene_symbol(path_to_key, protein_id):
    if not path_to_key or not os.path.exists(path_to_key):
        return "", "missing_path"

    try:
        if "NCBI_gtfs/ncbi_dataset/data/" in path_to_key:
            hits = lookup_ncbi_gtf(path_to_key, protein_id)
        elif "ensembl_gtfs/" in path_to_key:
            hits = lookup_ensembl_gtf(path_to_key, protein_id)
        elif path_to_key.endswith(".txt"):
            hits = lookup_inhouse_txt(path_to_key, protein_id)
        else:
            return "", "unknown_type"

        if len(hits) == 0:
            return "", "no_match"
        if len(hits) == 1:
            return hits[0], "ok"

        return "|".join(hits), "multiple_matches"

    except Exception as e:
        return "", f"error:{e}"


def main():
    parser = argparse.ArgumentParser(description="Map protein IDs to gene symbols for one CSV file")
    parser.add_argument("-i", "--input_csv", required=True, help="Single input CSV file")
    parser.add_argument("-o", "--output_dir", required=True, help="Directory for output CSV file")
    args = parser.parse_args()

    input_csv = args.input_csv
    output_dir = args.output_dir

    os.makedirs(output_dir, exist_ok=True)

    df = pd.read_csv(input_csv, dtype=str).fillna("")

    required = {"header", "rest", "PathtoNameKey"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {input_csv}: {', '.join(sorted(missing))}")

    gene_symbols = []
    statuses = []

    for _, row in df.iterrows():
        protein_id = row["rest"].strip()
        path_to_key = row["PathtoNameKey"].strip()

        gene_symbol, status = get_gene_symbol(path_to_key, protein_id)
        gene_symbols.append(gene_symbol)
        statuses.append(status)

    df["geneSymbol"] = gene_symbols
    df["geneSymbolStatus"] = statuses

    out_file = os.path.join(output_dir, os.path.basename(input_csv))
    df.to_csv(out_file, index=False)

    summary_df = pd.DataFrame([{
        "file": os.path.basename(input_csv),
        "rows": len(df),
        "ok": sum(s == "ok" for s in statuses),
        "multiple_matches": sum(s == "multiple_matches" for s in statuses),
        "no_match": sum(s == "no_match" for s in statuses),
        "missing_path": sum(s == "missing_path" for s in statuses),
        "unknown_type": sum(s == "unknown_type" for s in statuses),
        "errors": sum(s.startswith("error:") for s in statuses),
    }])

    summary_file = os.path.join(
        output_dir,
        os.path.basename(input_csv).replace(".csv", "_summary.csv")
    )
    summary_df.to_csv(summary_file, index=False)

    print(f"Done. Output written to: {out_file}")
    print(f"Summary written to: {summary_file}")


if __name__ == "__main__":
    main()