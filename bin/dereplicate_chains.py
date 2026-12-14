#!/usr/bin/env python3

import sys
import pandas as pd
from Bio import SeqIO

genes_tsv = sys.argv[1]
chains_fasta = sys.argv[2]
outfile = sys.argv[3]

df = pd.read_csv(genes_tsv, sep="\t")
df = df[["gene", "start", "end", "length", "gc_content", "evalue", "annotation_description"]]
dedup_df = df.drop_duplicates(subset=["length", "gc_content", "evalue", "annotation_description"])

diverse_genes = dedup_df["gene"].to_list()
target_paths = set()
for gene in diverse_genes:
    gene = gene.split("_")
    target_paths.add(f"{gene[0]}_{gene[1]}")

if len(target_paths) == 0:
    print("NO")
else:
    print("YES")

with open(outfile, "w") as out_f:
    for record in SeqIO.parse(chains_fasta, "fasta"):
        if record.id in target_paths:
            SeqIO.write(record, out_f, "fasta")
