#!/usr/bin/env python3

import sys
from pathlib import Path
from collections import defaultdict

FLIP = {'+': '-', '-': '+'}
COMP = str.maketrans('ATCG', 'TAGC') # for reverse complement


def parse_gfa(gfa: Path, length_cutoff: int) -> tuple[dict[str, str], set]:
    """
    Parse a GFA file and return nodes and edges:

    Args:
        gfa: Path to the GFA file
        length_cutoff: Maximum length of nodes to include
    
    Returns:
        nodes: Dictionary containing node_id as keys and sequences as values
            - Nodes are specified by 'S' (segment) lines in the GFA file
            - Only nodes with sequence length less than or equal to length_cutoff are included
            - Format: {node_id: sequence}
        edges: Set of oriented edges ((from_id, from_orient), (to_id, to_orient))
            - Edges are specified by 'L' (link) lines in the GFA file
            - To account for strand ambiguity, links are stored in both orientations ('+' and '-')
            - Format: {((from_id, from_orient), (to_id, to_orient))}
    """
    nodes = {}
    edges = set()
    with open(gfa, 'r') as f:
        for line in f:
            if line.startswith('S'):
                parts = line.strip().split('\t')
                node_id, sequence = parts[1], parts[2]
                if len(sequence) <= length_cutoff:
                    nodes[node_id] = sequence
            elif line.startswith('L'):
                parts = line.strip().split('\t')
                u, u_or, v, v_or = parts[1], parts[2], parts[3], parts[4]
                edges.add(((u, u_or), (v, v_or)))
                edges.add(((v, FLIP[v_or]), (u, FLIP[u_or])))
    return nodes, edges


def find_starter_nodes(nodes: dict[str, str], edges: set) -> list:
    """
    A starter node is defined as an oriented node (id, orient) with indegree 2 and outdegree 2
    All possible starter nodes are returned, regardless of whether they are part of a bubble chain

    Args:
        nodes: Dictionary of nodes {node_id: sequence}
        edges: Set of oriented edges ((from_id, from_orient), (to_id, to_orient))
    
    Returns:
        List of starter nodes
        - Format: [(node_id, orient)]
    """
    oriented = [(n, o) for n in nodes for o in '+-'] # Make a list of all nodes and all orientations
    indegree = {x: 0 for x in oriented} # Initialize indegree and outdegree dictionaries
    outdegree = {x: 0 for x in oriented}
    for frm, to in edges: # Count [in/out]degree for each node in each orientation, edges format as in parse_gfa
        if frm in outdegree:
            outdegree[frm] += 1
        if to in indegree:
            indegree[to] += 1
    return [x for x in oriented if indegree[x] == 2 and outdegree[x] == 2]


class Bubble:
    """
    In isolation, a bubble is defined as a source node with two successor nodes (a, b) that converge to a single sink 
    node. All source nodes have an in degree of 2 and and out degree of 2, and all successor nodes have an in degree of
    1 and an out degree of 1. A source node does not need to be a starter node, but all starter nodes are source nodes.
    All four nodes (source, a, b, sink) must be distinct segments to avoid loops or self-twins.

    Attributes:
        source: The source node (node_id, orient)
        a: The first successor node (node_id, orient)
        b: The second successor node (node_id, orient)
        sink: The sink node (node_id, orient)
    """
    def __init__(
        self, 
        source: tuple[str, str], 
        a: tuple[str, str], 
        b: tuple[str, str], 
        sink: tuple[str, str]
    ):
        self.source = source
        self.a = a
        self.b = b
        self.sink = sink


def find_bubble(source, succ, pred):
    """
    Return (a, b, sink) if the oriented node `source` opens a simple bubble.
    """
    if len(succ[source]) != 2:
        return None
    a, b = sorted(succ[source])
    for n in (a, b):
        if len(pred[n]) != 1 or len(succ[n]) != 1:
            return None
    (ta,), (tb,) = succ[a], succ[b]
    if ta != tb:
        return None
    # all four must be distinct segments (guards against loops/self-twins)
    if len({source[0], a[0], b[0], ta[0]}) != 4:
        return None
    return a, b, ta


def find_bubble_chains(starter_nodes, nodes, edges) -> list:
    """
    Return bubble chains as lists of (source, a, b, sink) oriented tuples.
    A chain on the + strand is also seen from the - strand; only one copy
    (the longest) is kept.
    """
    succ = defaultdict(set)
    pred = defaultdict(set)
    for u, v in edges:
        if u[0] in nodes and v[0] in nodes:
            succ[u].add(v)
            pred[v].add(u)

    bubbles = {}
    for s in starter_nodes:
        bubble = find_bubble(s, succ, pred)
        if bubble:
            bubbles[s] = bubble

    sinks = {b[2] for b in bubbles.values()}
    heads = [s for s in bubbles if s not in sinks]

    candidates = []
    for head in heads:
        chain, seen, cur = [], set(), head
        while cur in bubbles and cur not in seen:
            a, b, sink = bubbles[cur]
            seen.add(cur)
            chain.append((cur, a, b, sink))
            cur = sink
        if chain:
            candidates.append(chain)

    # Deduplicate strand-twins (and any overlaps) by segment ID, longest first
    candidates.sort(key=len, reverse=True)
    visited = set()
    chains = []
    for chain in candidates:
        segs = {n[0] for bub in chain for n in bub}
        if segs & visited:
            continue
        visited |= segs
        chains.append(chain)
    return chains


def fmt(x):
    return f"{x[0]}{x[1]}"


def oriented_seq(node, nodes):
    """Sequence of an oriented node: reverse complement if the strand is '-'."""
    seq = nodes[node[0]]
    return seq if node[1] == '+' else seq.translate(COMP)[::-1]


class BubbleTreeNode:
    __slots__ = ('label', 'seq', 'parent', 'left', 'right', 'depth')

    def __init__(self, label, seq, parent=None):
        self.label = label
        self.seq = seq
        self.parent = parent
        self.left = None
        self.right = None
        self.depth = 0 if parent is None else parent.depth + 1

    def is_leaf(self):
        return self.left is None and self.right is None


def build_binary_tree(chain, nodes):
    """
    Build a binary tree for one bubble chain.
    Root = first source. Level i (1..n) = choice at bubble i:
    left child = branch A + sink, right child = branch B + sink.
    The sink is the next bubble's source, so it is stored once per level.
    Returns the root.
    """
    root = BubbleTreeNode(fmt(chain[0][0]), oriented_seq(chain[0][0], nodes))
    frontier = [root]
    for source, a, b, sink in chain:
        sink_seq = oriented_seq(sink, nodes)
        next_frontier = []
        for parent in frontier:
            parent.left = BubbleTreeNode(f"{fmt(a)},{fmt(sink)}",
                                         oriented_seq(a, nodes) + sink_seq, parent)
            parent.right = BubbleTreeNode(f"{fmt(b)},{fmt(sink)}",
                                          oriented_seq(b, nodes) + sink_seq, parent)
            next_frontier += [parent.left, parent.right]
        frontier = next_frontier
    return root


def iter_leaves(root):
    """Depth-first, left-to-right, without recursion."""
    stack = [root]
    while stack:
        node = stack.pop()
        if node.is_leaf():
            yield node
        else:
            stack.append(node.right)   # pushed first so left is visited first
            stack.append(node.left)


def path_from_leaf(leaf):
    """Walk parent links back to the root; return (labels, full sequence)."""
    labels, seqs = [], []
    node = leaf
    while node is not None:
        labels.append(node.label)
        seqs.append(node.seq)
        node = node.parent
    return labels[::-1], ''.join(seqs[::-1])


def main():
    gfa = Path(sys.argv[1]) # GFA file to parse
    length_cutoff = int(sys.argv[2]) # Low-pass cutoff for node length
    outfile = sys.argv[3] # Output file for bubble chains

    nodes, edges = parse_gfa(gfa, length_cutoff)
    starter_nodes = find_starter_nodes(nodes, edges)
    print("Starter nodes:", [fmt(s) for s in starter_nodes])
    chains = find_bubble_chains(starter_nodes, nodes, edges)

    for i, chain in enumerate(chains, 1):
        print(f"Chain {i}: {len(chain)} bubbles, "
              f"{fmt(chain[0][0])} -> {fmt(chain[-1][3])}")
        for bub in chain:
            print("  ", tuple(fmt(n) for n in bub))

    # with open(outfile, 'w') as f:
    #     for i, chain in enumerate(chains, 1):
    #         root = build_binary_tree(chain, nodes)
    #         for j, leaf in enumerate(iter_leaves(root), 1):
    #             labels, seq = path_from_leaf(leaf)
    #             f.write(f">chain{i}_path{j} {' '.join(labels)}\n")
    #             f.write(f"{seq}\n")

    # There is a minimum prophage length, so we can filter out any bubble-chains that are too short
    # Some of these bubbles are actually SNPs, so to save time lets mask SNPs with N's


if __name__ == "__main__":
    main()