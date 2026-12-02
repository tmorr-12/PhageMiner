#!/usr/bin/env python3

import sys
from collections import defaultdict

FLIP = {'+': '-', '-': '+'}


def parse_gfa(gfa, length_cutoff):
    """
    Parse a GFA file. Returns {node_id: sequence} for nodes within the cutoff,
    and a set of oriented edges ((from_id, from_orient), (to_id, to_orient)).
    Every link is stored together with its reverse-complement equivalent, so
    it doesn't matter whether the file lists one or both forms.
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
                edges.add(((v, FLIP[v_or]), (u, FLIP[u_or])))   # complement
    return nodes, edges


def find_starter_nodes(nodes, edges):
    """
    Find starter nodes: oriented nodes (id, orient) with indegree 2 and
    outdegree 2, whose length is below the cutoff (enforced at parse time).
    """
    oriented = [(n, o) for n in nodes for o in '+-']
    indegree = {x: 0 for x in oriented}
    outdegree = {x: 0 for x in oriented}
    for frm, to in edges:
        if frm in outdegree:
            outdegree[frm] += 1
        if to in indegree:
            indegree[to] += 1
    return [x for x in oriented if indegree[x] == 2 and outdegree[x] == 2]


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


def traverse_bubble_chains(starter_nodes, nodes, edges) -> list:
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


def main():
    gfa = sys.argv[1] # GFA file to parse
    length_cutoff = int(sys.argv[2]) # Low-pass cutoff for node length

    nodes, edges = parse_gfa(gfa, length_cutoff)
    starter_nodes = find_starter_nodes(nodes, edges)
    # print("Starter nodes:", [fmt(s) for s in starter_nodes])
    chains = traverse_bubble_chains(starter_nodes, nodes, edges)
    # for i, chain in enumerate(chains, 1):
    #     print(f"Chain {i}: {len(chain)} bubbles, "
    #           f"{fmt(chain[0][0])} -> {fmt(chain[-1][3])}")
    #     for bub in chain:
    #         print("  ", tuple(fmt(n) for n in bub))

    # There is a minimum prophage length, so we can filter out any bubble-chains that are too short
    # Some of these bubbles are actually SNPs, so to save time lets mask SNPs with N's


if __name__ == "__main__":
    main()