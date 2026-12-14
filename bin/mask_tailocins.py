#!/usr/bin/env python3

import sys
import pandas as pd
from Bio import SeqIO

ID = sys.argv[1]
contigs = sys.argv[2]
tattle_eval_tsv = sys.argv[3]
outfile = sys.argv[4]

df = pd.read_csv(tattle_eval_tsv, sep="\t")
df = df[df["is_candidate"] == True]
exclude_ids = set(df["contig"].astype(str))

print(f"Contigs to exclude: {exclude_ids}")

with open(outfile, "w") as out_f:
    for record in SeqIO.parse(contigs, "fasta"):
        if record.id not in exclude_ids:
            SeqIO.write(record, out_f, "fasta")
