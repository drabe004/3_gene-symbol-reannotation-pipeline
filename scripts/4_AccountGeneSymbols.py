#!/usr/bin/env python3

import os
import glob
import argparse
import pandas as pd

def main():
    parser = argparse.ArgumentParser(description="Summarize gene symbol frequencies per file")
    parser.add_argument("-i", "--input_dir", required=True, help="Directory with CSVs containing geneSymbol and geneSymbolStatus")
    parser.add_argument("-o", "--output_file", required=True, help="Output summary CSV file")
    args = parser.parse_args()

    summary_rows = []

    for csv_file in glob.glob(os.path.join(args.input_dir, "*.csv")):
        df = pd.read_csv(csv_file, dtype=str).fillna("")

        required = {"geneSymbol", "geneSymbolStatus"}
        missing = required - set(df.columns)
        if missing:
            print(f"Skipping {os.path.basename(csv_file)}; missing columns: {', '.join(sorted(missing))}")
            continue

        labels = []
        for _, row in df.iterrows():
            if row["geneSymbolStatus"] == "no_match":
                labels.append("no_match")
            elif row["geneSymbol"].strip() == "":
                labels.append("blank")
            else:
                labels.append(row["geneSymbol"].strip())

        counts = pd.Series(labels).value_counts(dropna=False)
        total = counts.sum()

        row_out = {"Filename": os.path.basename(csv_file)}

        i = 1
        for symbol, count in counts.items():
            pct = (count / total) * 100
            row_out[f"symb{i}"] = symbol
            row_out[f"%symbol{i}"] = round(pct, 2)
            i += 1

        summary_rows.append(row_out)

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(args.output_file, index=False)

    print(f"Wrote summary to: {args.output_file}")

if __name__ == "__main__":
    main()