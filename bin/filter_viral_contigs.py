#!/usr/bin/env python3

import argparse
from pathlib import Path
from collections import defaultdict
import gzip

import pandas as pd
from Bio import SeqIO


def parse_args():
    parser = argparse.ArgumentParser("Filter viral contigs based on specified criteria")
    parser.add_argument("--id", type=str, required=True, help="ID of sample")
    parser.add_argument("--checkv_summary", type=Path, required=True, help="Path to CheckV summary .tsv file")
    parser.add_argument("--checkv_viral_fasta", type=Path, required=True, help="Path to CheckV viruses .fna")
    parser.add_argument("--checkv_proviral_fasta", type=Path, required=True, help="Path to CheckV proviruses .fna file")
    parser.add_argument("--min_completeness", type=float, required=True, help="Minimum CheckV completeness")
    return parser.parse_args()


def store_contigs(fasta):
    opener = gzip.open if str(fasta).endswith(".gz") else open
    contig_dict = {}
    with opener(fasta, "rt") as f:
        for rec in SeqIO.parse(f, "fasta"):
            contig_dict[rec.id] = rec
    return contig_dict


def main():
    args = parse_args()

    df = pd.read_csv(args.checkv_summary, sep="\t")
    df = df[df["completeness"] >= args.min_completeness]
    completeness = df["contig_id"].to_list()
    
    viral_contigs = store_contigs(args.checkv_viral_fasta)
    proviral_contigs = store_contigs(args.checkv_proviral_fasta)
    
    with open(f"{args.id}_filtered.fna", "w") as out_f:
        for c in completeness:
            rec = None
            if c in viral_contigs.keys():
                rec = viral_contigs[c]
            if f"{c}_1" in proviral_contigs.keys():
                rec = proviral_contigs[f"{c}_1"]
            if rec:
                SeqIO.write(rec, out_f, "fasta")
    

if __name__ == "__main__":
    main()
