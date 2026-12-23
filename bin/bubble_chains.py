#!/usr/bin/env python3

"""
This script takes a GFA file output by unicycler, searches for Bubble chains and outputs a fasta file containing 
n iterations of possible sequence order. This fasta file is analysed by geNomad to viral sequence and annotated to 
reveal genes previously hidden by a fragmented assembly graph
"""

import argparse
import logging
import math
import random
import subprocess
from collections import defaultdict
from itertools import product
from pathlib import Path
from typing import NamedTuple

from Bio import SeqIO
import pandas as pd

FLIP = {'+': '-', '-': '+'}
COMP = str.maketrans('ATCG', 'TAGC')
LOG = logging.getLogger(__name__)

class OrNode(NamedTuple):
    """An oriented node is a node with a strand orientation, e.g. ('12', '+') or ('13', '-')."""
    id: str
    orient: str

    def __str__(self) -> str:
        return f"{self.id}{self.orient}"

    def __repr__(self):
        return f"{self.id}{self.orient}"

    def flip(self):
        """Flip the orientation of the node to account for strand ambiguity"""
        return OrNode(self.id, FLIP[self.orient])

    def get_seq(self, seq_dict: dict[str, str]) -> str:
        """Retrieve sequence of node"""
        s = seq_dict[self.id]
        return s if self.orient == '+' else s.translate(COMP)[::-1]

class Bubble(NamedTuple):
    """A Bubble™ is defined as a source node with two successor nodes (a, b) that converge to a single sink node"""
    source: OrNode
    a: OrNode
    b: OrNode
    sink: OrNode

    def __repr__(self):
        return f"[{self.source}, {self.a}, {self.b}, {self.sink}]"


def parse_gfa(gfa: Path, length_cutoff: int) -> tuple[dict[str, str], set[OrNode, OrNode]]:
    """Parse GFA file and return dictionary of sequences and set of edges"""
    seq_dict = {}
    edges = set()
    with open(gfa, 'r') as f:
        for line in f:
            if line.startswith('S'): # nodes are specified by 'S' (segment) lines
                parts = line.strip().split('\t')
                node_id, sequence = parts[1], parts[2]
                if len(sequence) <= length_cutoff: # only nodes less than or equal to length_cutoff are included
                    seq_dict[node_id] = sequence
            elif line.startswith('L'): # edges are specified by 'L' (link) lines
                parts = line.strip().split('\t')
                a = OrNode(id=parts[1], orient=parts[2])
                b = OrNode(id=parts[3], orient=parts[4])
                edges.add((a, b))
                edges.add((b.flip(), a.flip()))
    return seq_dict, edges


def find_bubble(source: OrNode, succ: defaultdict[set], pred: defaultdict[set]) -> Bubble | None:
    """Screen node against criteria to find bubbles"""
    if len(pred[source]) != 2: # if indegree of source is not 2, it cannot be a bubble
        return None

    if len(succ[source]) != 2: # if outdegree of source is not 2, it cannot be a bubble
        return None

    a, b = sorted(succ[source])
    for n in (a, b):
        if len(pred[n]) != 1 or len(succ[n]) != 1: # if a/b node's [in/out]degree != 1, it cannot be a bubble
            return None

    (ta,), (tb,) = succ[a], succ[b] # if a and b do not converge on the same sink, it cannot be a bubble
    if ta != tb:
        return None

    if len({source.id, a.id, b.id, ta.id}) != 4: # if the four nodes are not distinct, it cannot be a bubble
        return None

    return Bubble(source, a, b, ta)


def find_bubble_chains(edges: set[OrNode, OrNode], seq_dict: dict[str, str], min_length: int) -> list[list[Bubble]]:
    """Find bubble chains in the adjacency list (edges)"""
    succ, pred = defaultdict(set), defaultdict(set)
    for u, v in edges:
        succ[u].add(v)
        pred[v].add(u)

    bubble_dict = {}
    for source in list(succ):
        bubble = find_bubble(source, succ, pred)
        if bubble:
            bubble_dict[source] = bubble

    sources = [b.source for b in bubble_dict.values()]

    candidates = []
    for source in sources:
        chain = []
        seen = set()
        curr = source
        while curr in bubble_dict and curr not in seen:
            bubble = bubble_dict[curr]
            chain.append(bubble)
            seen.add(curr)
            curr = bubble.sink
        if chain:
            candidates.append(chain)

    candidates = sorted(candidates, key=len, reverse=True)
    chains = []
    visited = set()
    for chain in candidates:
        segments = {node.id for bubble in chain for node in bubble}
        if segments & visited:
            continue
        visited |= segments
        chains.append(chain)

    filtered_chains = []
    for chain in chains:
        total = len(seq_dict[chain[0].source.id])
        for bubble in chain:
            total += max(len(seq_dict[bubble.a.id]), len(seq_dict[bubble.b.id]))
            total += len(seq_dict[bubble.sink.id])
        if total >= min_length:
            filtered_chains.append(chain)
    return filtered_chains


def iter_paths(chain: list[Bubble], seq_dict: dict[str, str], max_paths: int | None, n_paths: int, rng: random.Random):
    """
    Yield (labels, sequence) for paths through a chain
    If the chain has more than max_paths paths, yield a random sample of max_paths distinct paths instead
    """
    head_label = str(chain[0].source)
    head_seq = chain[0].source.get_seq(seq_dict)

    options = [] # one list of (label, seq) choices per bubble
    for b in chain:
        sink_seq = b.sink.get_seq(seq_dict)
        options.append([
            (f"{b.a} {b.sink}", b.a.get_seq(seq_dict) + sink_seq),
            (f"{b.b} {b.sink}", b.b.get_seq(seq_dict) + sink_seq),
        ])

    if max_paths is None or n_paths <= max_paths:
        combos = product(*options)
    else:
        # Draw distinct path indices, then decode each one (mixed radix) into one choice per bubble
        indices = set()
        while len(indices) < max_paths:
            indices.add(rng.randrange(n_paths))

        def decode(idx: int) -> list[tuple[str, str]]:
            combo = []
            for opts in options:
                idx, r = divmod(idx, len(opts))
                combo.append(opts[r])
            return combo

        combos = (decode(i) for i in sorted(indices))

    for combo in combos:
        labels = [head_label] + [c[0] for c in combo]
        yield labels, head_seq + ''.join(c[1] for c in combo)


def run_mmseqs2(ID: str, it: Path, outdir: Path, min_seq_id: str, coverage: str, cov_mode: str, threads: str) -> Path:
    prefix = outdir / f"{ID}_cluster"
    tmp_dir = outdir / f"{ID}_tmp" 
    rep_seq = Path(f"{prefix}_rep_seq.fasta")
    cmd = [
        "mmseqs", "easy-cluster",
        it,
        prefix,
        tmp_dir,
        "--min-seq-id", min_seq_id,
        "-c", coverage,
        "--cov-mode", cov_mode,
        "--threads", threads
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
       print(f"MMseqs2 failed: {e}\n{e.returncode}\n{e.stderr}")
       raise
    return rep_seq


def run_genomad(ID: str, contigs: Path, genomad_db: Path, mode: str, outdir: Path, threads: str) -> Path:
    genomad_out = outdir / "genomad_out"

    anno_cmd = [
        "genomad", 
        "annotate",
        "--threads", threads,
        "--cleanup",
        str(contigs),
        str(genomad_out),
        str(genomad_db),
    ]
    try:
        subprocess.run(anno_cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
       print(f"geNomad failed: {e}\n{e.returncode}\n{e.stderr}")
       raise

    provir_cmd = [
        "genomad",
        "find-proviruses",
        "--cleanup",
        "--threads", threads,
        str(contigs),
        str(genomad_out),
        str(genomad_db),
    ]
    try:
        subprocess.run(provir_cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
       print(f"geNomad failed: {e}\n{e.returncode}\n{e.stderr}")
       raise

    genes = genomad_out / f"{ID}_cluster_rep_seq_find_proviruses" / f"{ID}_cluster_rep_seq_provirus_genes.tsv"
    return genes


def dereplicate_chains(genes_tsv: Path, chains_fasta: Path, outfile: Path):
    df = pd.read_csv(genes_tsv, sep="\t")
    df = df[["gene", "start", "end", "length", "gc_content", "evalue", "annotation_description"]]
    dedup_df = df.drop_duplicates(subset=["length", "gc_content", "evalue", "annotation_description"])

    diverse_genes = dedup_df["gene"].to_list()
    target_paths = set()
    for gene in diverse_genes:
        gene = gene.split("_")
        target_paths.add(f"{gene[0]}_{gene[1]}")

    with open(outfile, "w") as out_f:
        for record in SeqIO.parse(chains_fasta, "fasta"):
            if record.id in target_paths:
                SeqIO.write(record, out_f, "fasta")


def parse_args():
    parser = argparse.ArgumentParser(description="Build iterations of fragmented prophage sequence for gene discovery")
    parser.add_argument("-i", "--id", type=str, required=True, help="Sample ID")
    parser.add_argument("-g", "--gfa", type=Path, required=True, help="GFA file to parse")
    parser.add_argument("-o", "--outdir", type=Path, default=Path.cwd(), help="Path to output directory")
    parser.add_argument("-l", "--length_cutoff", type=int, default=50000, help="Low-pass cutoff for node length")
    parser.add_argument("-m", "--min_length", type=int, default=3000, help="Minimum prophage length")
    parser.add_argument("-x", "--max_paths", type=int, default=1000, help="Maximum number of paths to output")
    parser.add_argument("-v", "--verbose",action="store_true",help="Enable verbose logging")
    parser.add_argument("-s", "--seed", type=int, default=None, help="Random seed for path sampling")
    parser.add_argument("-t", "--threads", type=str, default="8", help="No. threads for MMseqs2 and geNomad")

    mmseqs2 = parser.add_argument_group("MMseqs2")
    mmseqs2.add_argument("--min_seq_id", type=str, default="0.5", help="Minimum sequence clustering identity")
    mmseqs2.add_argument("--coverage", type=str, default="0.8", help="Fraction of aligned residues (see --cov-mode)")
    mmseqs2.add_argument("--cov_mode", type=str, default="1", help="MMseqs coverage mode")

    genomad = parser.add_argument_group("geNomad")
    genomad.add_argument("--genomad_db", type=Path, required=True, help="Path to geNomad database")
    genomad.add_argument("--mode", type=str, required=True, help="geNomad mode, reccommended: 'conservative'")
    return parser.parse_args()


def setup_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO

    logging.basicConfig(
        level=level,
        format="%(levelname)s - %(message)s",
        force=True,
    )


def main():
    args = parse_args()
    setup_logging(args.verbose)

    LOG.info(f"Parsing GFA -> '{args.gfa}'")

    seq_dict, edges = parse_gfa(args.gfa, args.length_cutoff)

    LOG.info(f"Found {len(seq_dict)} contigs and {len(edges)} edges")

    chains = find_bubble_chains(edges, seq_dict, args.min_length)
    
    if len(chains) == 0:
        Path(f"{args.id}_derep.fna").touch()
        return

    LOG.info(f"Found {len(chains)} bubble chains...")

    rng = random.Random(args.seed)
    iterations_fna = args.outdir / f"{args.id}_iterations.fna"
    with open(iterations_fna, 'w') as f:
        for i, chain in enumerate(chains, 1):
            n_paths = 2 ** len(chain)
            if n_paths > args.max_paths:
                LOG.info(f"Chain {i}: {len(chain)} bubbles -> {n_paths} paths, sampling {args.max_paths}")
            else:
                LOG.info(f"Chain {i}: {len(chain)} bubbles -> {n_paths} paths")
            for j, (labels, seq) in enumerate(iter_paths(chain, seq_dict, args.max_paths, n_paths, rng), 1):
                f.writelines(f">chain{i}_path{j} {' '.join(labels)}\n{seq}\n")

    LOG.info("Clustering bubble chains with MMseqs2...")

    rep_seq = run_mmseqs2(
        args.id, 
        iterations_fna, 
        args.outdir, 
        args.min_seq_id, 
        args.coverage, 
        args.cov_mode, 
        args.threads
    )
    
    LOG.info("Finding viral genes with geNomad...")

    genes = run_genomad(
        args.id, 
        rep_seq,
        args.genomad_db,
        args.mode,
        args.outdir,
        args.threads
    )

    LOG.info("Writing dereplicated chains...")

    dereplicate_chains(genes, rep_seq, f"{args.id}_derep.fna")

    LOG.info("Done!")


if __name__ == "__main__":
    main()
