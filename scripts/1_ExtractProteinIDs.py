#!/usr/bin/env python3
"""Extract species and protein identifiers from FASTA headers."""
import argparse
import csv
from pathlib import Path

FASTA_SUFFIXES = {".fa", ".faa", ".fasta", ".fas", ".fna"}

def iter_headers(path: Path):
    with path.open(encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith(">"):
                yield line[1:].strip()

def split_header(header: str):
    if "_" not in header:
        return header, ""
    return header.split("_", 1)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i','--input_dir',required=True,type=Path)
    p.add_argument('-o','--output_dir',required=True,type=Path)
    p.add_argument('--overwrite',action='store_true')
    a=p.parse_args()
    if not a.input_dir.is_dir(): p.error(f"Input directory not found: {a.input_dir}")
    a.output_dir.mkdir(parents=True,exist_ok=True)
    files=sorted(x for x in a.input_dir.iterdir() if x.is_file() and x.suffix.lower() in FASTA_SUFFIXES)
    if not files: p.error(f"No FASTA files found in {a.input_dir}")
    for fasta in files:
        out=a.output_dir/f"{fasta.name}.csv"
        if out.exists() and not a.overwrite:
            print(f"Skipping existing: {out}")
            continue
        with out.open('w',newline='') as h:
            w=csv.writer(h); w.writerow(['header','rest'])
            for hdr in iter_headers(fasta): w.writerow(split_header(hdr))
        print(f"Wrote: {out}")
if __name__=='__main__': main()
