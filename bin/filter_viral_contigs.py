#!/usr/bin/env python3

"""
Contigs pass filter if they satisfy at least 2 of 3 criteria:
    - n_hallmarks >= 2 (genomad)
    - viral_genes >= 5 (checkv)
    - completeness >= 50.0 (checkv)
"""

import argparse
from pathlib import Path
from collections import defaultdict
import gzip
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser("Filter viral contigs based on specified criteria")
    parser.add_argument("--id", type=str, required=True, help="ID of sample")

    parser.add_argument("--genomad_summary", type=Path, required=True, help="Path to geNomad summary .tsv file")
    parser.add_argument("--checkv_summary", type=Path, required=True, help="Path to CheckV summary .tsv file")

    parser.add_argument("--checkv_viral_fasta", type=Path, required=True, help="Path to CheckV viruses .fna")
    parser.add_argument("--checkv_proviral_fasta", type=Path, required=True, help="Path to CheckV proviruses .fna file")

    parser.add_argument("--min_hallmarks", type=int, required=True, help="Minimum number of geNomad hallmarks")
    parser.add_argument("--min_viral_genes", type=int, required=True, help="Minimum number of CheckV viral genes")
    parser.add_argument("--min_completeness", type=float, required=True, help="Minimum CheckV completeness")

    return parser.parse_args()


def parse_summary(summary, filter_col, filter_val, id_col):
    df = pd.read_csv(summary, sep="\t")
    df = df[df[filter_col] >= filter_val]
    return df[id_col].to_list()


def store_contigs(fasta):
    opener = gzip.open if str(fasta).endswith(".gz") else open
    contig_dict = {}
    name = None
    chunks = []

    with opener(fasta, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    contig_dict[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)

        if name is not None:  # final contig
            contig_dict[name] = "".join(chunks)

    return contig_dict


def main():
    args = parse_args()

    hallmarks = parse_summary(args.genomad_summary, "n_hallmarks", args.min_hallmarks, "seq_name")
    viral_genes = parse_summary(args.checkv_summary, "viral_genes", args.min_viral_genes, "contig_id")
    completeness = parse_summary(args.checkv_summary, "completeness", args.min_completeness, "contig_id")
    
    pass_count, candidate_list = defaultdict(int), set()
    for candidates in [hallmarks, viral_genes, completeness]:
        for idn in candidates:
            pass_count[idn] += 1
            if pass_count[idn] >= 2:
                candidate_list.add(idn)
    
    viral_contigs = store_contigs(args.checkv_viral_fasta)
    proviral_contigs = store_contigs(args.checkv_proviral_fasta)
    
    with open(f"{args.id}_filtered.fna", "w") as out_f:
        for candidate in candidate_list:
            out_f.write(f">{candidate}\n")
            if candidate in viral_contigs.keys():
                out_f.write(f"{viral_contigs[candidate]}\n")
            if f"{candidate}_1" in proviral_contigs.keys():
                out_f.write(f"{proviral_contigs[f"{candidate}_1"]}\n")
    

if __name__ == "__main__":
    main()
