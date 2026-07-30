#!/usr/bin/env python3
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description="Extract species header and remaining protein ID text from FASTA headers")
    parser.add_argument("-i", "--input_dir", required=True)
    parser.add_argument("-o", "--output_dir", required=True)
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    for fasta in sorted(input_dir.glob("*.fa*")):
        output_file = output_dir / f"{fasta.name}.csv"
        with fasta.open() as source, output_file.open("w") as out:
            out.write("header,rest\n")
            for line in source:
                if not line.startswith(">"):
                    continue
                header = line[1:].rstrip("\n")
                first, sep, rest = header.partition("_")
                if sep:
                    out.write(f"{first},{rest}\n")


if __name__ == "__main__":
    main()
