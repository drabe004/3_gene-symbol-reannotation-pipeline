#!/usr/bin/env python3
"""Attach each species' annotation-file path to protein-ID tables."""
import argparse
from pathlib import Path
import pandas as pd

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i','--input_dir',required=True,type=Path)
    p.add_argument('-k','--key_file',required=True,type=Path)
    p.add_argument('-o','--output_dir',required=True,type=Path)
    p.add_argument('--species_column',default='Species Name From Tree No Underscores')
    p.add_argument('--path_column',default='PathtoNameKey')
    a=p.parse_args()
    if not a.input_dir.is_dir(): p.error(f"Input directory not found: {a.input_dir}")
    if not a.key_file.is_file(): p.error(f"Key file not found: {a.key_file}")
    a.output_dir.mkdir(parents=True,exist_ok=True)
    key=pd.read_csv(a.key_file,dtype=str).fillna('')
    missing={a.species_column,a.path_column}-set(key.columns)
    if missing: raise ValueError('Key file missing columns: '+', '.join(sorted(missing)))
    keymap=dict(zip(key[a.species_column].str.strip(),key[a.path_column].str.strip()))
    for f in sorted(a.input_dir.glob('*.csv')):
        df=pd.read_csv(f,dtype=str).fillna('')
        if 'header' not in df.columns:
            print(f"Skipping {f.name}: no header column"); continue
        species=df['header'].str.strip().str.replace('_','',regex=False)
        df[a.path_column]=species.map(keymap).fillna('')
        missing_species=df.loc[df[a.path_column].eq(''),'header'].drop_duplicates().tolist()
        if missing_species: print(f"{f.name}: {len(missing_species)} species missing from key")
        out=a.output_dir/f.name; df.to_csv(out,index=False); print(f"Wrote: {out}")
if __name__=='__main__': main()
