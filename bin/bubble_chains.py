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
from collections import defaultdict
from itertools import product
from pathlib import Path
from typing import NamedTuple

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


def parse_args():
    parser = argparse.ArgumentParser(description="Build iterations of fragmented prophage sequence for gene discovery")
    parser.add_argument("-g", "--gfa", type=Path, required=True, help="GFA file to parse")
    parser.add_argument("-o", "--outfile", type=Path, default=Path.cwd() / "iterations.fna", help="Output file for bubble chains")
    parser.add_argument("-l", "--length_cutoff", type=int, default=50000, help="Low-pass cutoff for node length")
    parser.add_argument("-m", "--min_length", type=int, default=3000, help="Minimum prophage length")
    parser.add_argument("-x", "--max_paths", type=int, default=1000, help="Maximum number of paths to output")
    parser.add_argument("-v", "--verbose",action="store_true",help="Enable verbose logging")
    parser.add_argument("-s", "--seed", type=int, default=None, help="Random seed for path sampling")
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

    gfa = args.gfa
    length_cutoff = args.length_cutoff
    min_length = args.min_length
    max_paths = args.max_paths
    outfile = args.outfile
    seed = args.seed

    LOG.info(f"Parsing GFA -> '{gfa}'")

    seq_dict, edges = parse_gfa(gfa, length_cutoff)

    LOG.info(f"Found {len(seq_dict)} contigs and {len(edges)} edges")

    chains = find_bubble_chains(edges, seq_dict, min_length)

    LOG.info(f"Found {len(chains)} bubble chains...")

    for i, chain in enumerate(chains, 1):
        LOG.debug(f"Chain {i}: {len(chain)} bubbles")
        for bubble in chain:
            LOG.debug(f"\t{bubble}")

    rng = random.Random(seed)

    with open(outfile, 'w') as f:
        for i, chain in enumerate(chains, 1):
            n_paths = 2 ** len(chain)
            if n_paths > max_paths:
                LOG.info(f"Chain {i}: {len(chain)} bubbles -> {n_paths} paths, sampling {max_paths}")
            else:
                LOG.info(f"Chain {i}: {len(chain)} bubbles -> {n_paths} paths")
            for j, (labels, seq) in enumerate(iter_paths(chain, seq_dict, max_paths, n_paths, rng), 1):
                f.writelines(f">chain{i}_path{j} {' '.join(labels)}\n{seq}\n")


if __name__ == "__main__":
    main()
