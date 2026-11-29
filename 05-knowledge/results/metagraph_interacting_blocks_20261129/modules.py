"""Exact owner walk, module and blue automorphism calculations using the frozen atlases."""
import csv
import gzip
import json
from collections import Counter, defaultdict
from itertools import islice
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1]
SMALL = RESULTS / "merged_metagraph_black_quotient_bridges_20261020"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def colors(signatures):
    names = {}
    return [names.setdefault(signature, len(names)) for signature in signatures]


def load_network(n):
    if n < 8:
        atlas = json.loads((SMALL / f"census_n{n}.json").read_text())
        masses = [row["mass"] for row in atlas["nodes"]]
        edges = defaultdict(lambda: [0, 0])
        for color, name in enumerate(("blue_edges", "paired_black_edges")):
            for u, v, weight in atlas[name]:
                edges[u, v][color] = weight
        triples = ((u, v, b, q) for (u, v), (b, q) in edges.items())
    else:
        directory = RESULTS / "metagraph_order8_20261023"
        with (directory / "merged_nodes.tsv").open() as stream:
            masses = [int(row["fibre"]) for row in csv.DictReader(stream, delimiter="\t")]

        def literal_edges():
            with gzip.open(directory / "merged_edges.tsv.gz", "rt") as stream:
                for line in islice(stream, 1, None):
                    u, v, b, black = map(int, line.split())
                    require(black % 2 == 0, "unpaired black line")
                    yield u, v, b, black // 2

        triples = literal_edges()
    graph = [{} for _ in masses]
    for u, v, blue, paired in triples:
        diagonal = 1 + int(u == v)
        graph[u][v] = graph[v][u] = (blue * diagonal, paired * diagonal)
    require([sum(b + 2*q for b, q in row.values()) for row in graph] == masses,
            "literal degree / vertex indexing")
    return graph


def walk_fingerprints(graph, black_only=False):
    values = [1] * len(graph)
    signatures = [()] * len(graph)
    counts = []
    for _ in range(3):
        values = [sum((q if black_only else b + 2*q) * values[j]
                      for j, (b, q) in row.items()) for row in graph]
        signatures = [s + (v,) for s, v in zip(signatures, values)]
        counts.append(len(set(signatures)))
    return counts, signatures


def pivot_blocks(graph, pivot):
    # Each current block is split only by vertices outside that block.
    groups = [int(u == pivot) for u in range(len(graph))]
    while True:
        signatures = ((groups[u], tuple(sorted((v, edge) for v, edge in row.items()
                                               if groups[v] != groups[u])))
                      for u, row in enumerate(graph))
        updated = colors(signatures)
        if len(set(updated)) == len(set(groups)):
            return len(set(updated))
        groups = updated


def closure(graph, p, q):
    members = {p, q}
    pending = [q]
    while pending and len(members) < len(graph):
        u = pending.pop()
        for w in (graph[u].keys() | graph[p].keys()) - members:
            if graph[u].get(w) != graph[p].get(w):
                members.add(w)
                pending.append(w)
    return len(members)


def active_blue(n, graph=None):
    if graph is not None:
        ids = [u for u, row in enumerate(graph) if any(b for b, _ in row.values())]
        idx = {u: i for i, u in enumerate(ids)}
        return [{idx[j]: b for j, (b, _) in graph[u].items() if b} for u in ids]
    require(n == 9, "unknown blue-only atlas")
    pairs = []
    codes = set()
    with gzip.open(RESULTS / "blue_quotient_20261020b/n9_blue.tsv.gz", "rt") as stream:
        for line in islice(stream, 1, None):
            u, v, w = map(int, line.split())
            codes.update((u, v))
            pairs.append((u, v, w))
    idx = {u: i for i, u in enumerate(sorted(codes))}
    blue = [{} for _ in codes]
    for u, v, w in pairs:
        blue[idx[u]][idx[v]] = blue[idx[v]][idx[u]] = (1 + (u == v)) * w
    return blue


def blue_partition(graph):
    groups = [0] * len(graph)
    while True:
        signatures = []
        for u, row in enumerate(graph):
            counts = Counter()
            for v, weight in row.items():
                counts[groups[v]] += weight
            signatures.append((groups[u], tuple(sorted(counts.items()))))
        updated = colors(signatures)
        if len(set(updated)) == len(set(groups)):
            cells = defaultdict(list)
            for u, group in enumerate(updated):
                cells[group].append(u)
            return updated, cells
        groups = updated


def synchronization(graph, groups, cells):
    links = [set() for _ in cells]
    for cell, (u, v) in cells.items():
        targets = {groups[j] for j in graph[u].keys() | graph[v].keys()}
        for neighbor in targets - {cell}:
            a, b = cells[neighbor]
            if graph[u].get(a, 0) != graph[u].get(b, 0):
                links[cell].add(neighbor)
    component = {0}
    pending = [0]
    while pending:
        fresh = links[pending.pop()] - component
        pending.extend(fresh)
        component.update(fresh)
    return len(component)


def actual_switch(n):
    atlas = json.loads((SMALL / f"census_n{n}.json").read_text())
    perm = atlas["reflection_permutation"]
    mask = sum(1 << i for i, j in enumerate(perm) if i == j)
    mate = {}
    for word, u in enumerate(atlas["pi"]):
        if all(((word >> i) ^ (word >> j)) & 1 == 0 for i, j in enumerate(perm)):
            v = atlas["pi"][word ^ mask]
            require(u != v and mate.setdefault(u, v) == v, "owner descent")
    lines = {(u, v): m for u, v, m in atlas["blue_edges"]}
    require(all(lines[tuple(sorted((mate[u], mate[v])))] == m
                for (u, v), m in lines.items()), "blue adjacency")
    return sorted((u, v) for u, v in mate.items() if u < v)


def compare_sheet_counts(n, cells):
    if n in (5, 7):
        atlas = json.loads((SMALL / f"census_n{n}.json").read_text())
        pairs = actual_switch(n)
        records = {}
        for node in atlas["nodes"]:
            cls = atlas["classes"][node["classes"][0]]
            records[node["node"]] = cls["H"], cls["aut"]
    else:
        # active_blue(9) numbers vertices in sorted canonical-code order.
        path = RESULTS / "blue_quotient_20261020b/n9_classes.tsv.gz"
        with gzip.open(path, "rt") as stream:
            rows = sorted((int(row["code"]), int(row["SC_H"]), int(row["Aut"]))
                          for row in csv.DictReader(stream, delimiter="\t")
                          if int(row["blue_mass"]) > 0)
        records = {i: (h, aut) for i, (_, h, aut) in enumerate(rows)}
        pairs = list(cells.values())
    require(2 * len(pairs) == sum(len(cell) for cell in cells.values()), "sheet census")
    consecutive = []
    for a, b in pairs:
        (low, aut_low), (high, aut_high) = sorted((records[a], records[b]))
        require((high - low) % 4 == 2, "sheet counts failed opposite residues modulo four")
        if high == low + 2:
            require(aut_low == aut_high == 1, "nonrigid consecutive pair")
            consecutive.append((low, high))
    return sorted(consecutive)


def main():
    expected = {4: (3, 3, 3), 5: (8, 10, 10), 6: (23, 33, 34),
                7: (118, 271, 272), 8: (423, 3525, 3528)}
    for n in range(4, 10):
        graph = load_network(n) if n < 9 else None
        if graph is not None:
            counts, signatures = walk_fingerprints(graph)
            require(tuple(counts) == expected[n], "walk counts")
            pivots = (pivot_blocks(graph, 0), pivot_blocks(graph, 1), closure(graph, 0, 1))
            require(pivots == (len(graph),) * 3, "proper module")
            qcounts, _ = walk_fingerprints(graph, black_only=True)
            if n >= 5:
                active = sum(any(q for _, q in row.values()) for row in graph)
                require(qcounts[-1] == active + 1, "black-active fingerprint")
            print(n, "literal", counts, "paired black", qcounts, "module certificate", pivots)
            duplicates = defaultdict(list)
            for u, s in enumerate(signatures):
                duplicates[s[:2]].append((u, s[-1]))
            print("  unresolved after two literal steps",
                  {k: vs for k, vs in duplicates.items() if len(vs) > 1})
        blue = active_blue(n, graph)
        groups, cells = blue_partition(blue)
        sizes = Counter(map(len, cells.values()))
        print("  active blue cell sizes and frequencies", sorted(sizes.items()))
        if n in (7, 9):
            require(sizes == {2: len(blue) // 2}, "doubleton partition")
            require(synchronization(blue, groups, cells) == len(cells), "disconnected constraints")
        if n in (5, 7, 9):
            print("  consecutive sheet counts", compare_sheet_counts(n, cells))
        if n in (5, 7):
            pairs = actual_switch(n)
            print("  all-matching pairs", pairs if n == 5 else len(pairs))


if __name__ == "__main__":
    main()
