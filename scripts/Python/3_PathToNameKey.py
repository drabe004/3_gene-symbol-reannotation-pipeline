#!/usr/bin/env python3

import os
import glob
import pandas as pd
import argparse

parser = argparse.ArgumentParser(description="Add PathtoNameKey values to extracted protein-ID CSV files")
parser.add_argument("-i", "--input_dir", required=True)
parser.add_argument("-k", "--key_file", required=True)
parser.add_argument("-o", "--output_dir", required=True)
args = parser.parse_args()

protein_dir = args.input_dir
key_file = args.key_file
out_dir = args.output_dir

os.makedirs(out_dir, exist_ok=True)

key_df = pd.read_csv(key_file, dtype=str).fillna("")
key_df["SpeciesKey"] = key_df["Species Name From Tree No Underscores"].str.strip()

key_map = dict(zip(
    key_df["SpeciesKey"],
    key_df["PathtoNameKey"].str.strip()
))

for csv_file in glob.glob(os.path.join(protein_dir, "*.csv")):
    df = pd.read_csv(csv_file, dtype=str).fillna("")

    if "header" not in df.columns:
        print(f"Skipping {csv_file} (no header column)")
        continue

    df["SpeciesKey"] = df["header"].str.strip().str.replace("_", "", regex=False)
    df["PathtoNameKey"] = df["SpeciesKey"].map(key_map).fillna("")

    missing = df[df["PathtoNameKey"] == ""]
    if not missing.empty:
        print(f"No match in {os.path.basename(csv_file)} for:")
        for sp in missing["header"].unique():
            print(f"  {sp}")

    df = df.drop(columns=["SpeciesKey"])

    out_file = os.path.join(out_dir, os.path.basename(csv_file))
    df.to_csv(out_file, index=False)

print("Done.")