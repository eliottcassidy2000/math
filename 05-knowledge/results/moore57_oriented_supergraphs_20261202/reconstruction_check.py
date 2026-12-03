"""Decode a labelled Moore support using only its order, degree and cyclic triples."""
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path


def cyclic_table(adjacency):
    """Each upper triangular entry is a bit set of third vertices."""
    size = len(adjacency)
    outgoing = [0] * size
    for u, v in combinations(range(size), 2):
        tail, head = (v, u) if v in adjacency[u] else (u, v)
        outgoing[tail] |= 1 << head
    return {(u, v): (outgoing[u] & ~outgoing[v] & ~(1 << v)
                     if outgoing[v] & (1 << u)
                     else outgoing[v] & ~outgoing[u] & ~(1 << u))
            for u, v in combinations(range(size), 2)}


def decode(size, degree, cyclic, propagate_only=False):
    """None denotes an undetermined pair if the degree-57 proof does not apply."""
    pairs = list(combinations(range(size), 2))
    support = {}
    out = [0] * size
    incoming = [0] * size
    def record(u, v, graph_edge):
        support[u, v] = graph_edge
        tail, head = (v, u) if graph_edge else (u, v)
        out[tail] |= 1 << head
        incoming[head] |= 1 << tail

    for u, v in pairs:
        many = cyclic[u, v].bit_count() > 2 * degree - 1
        if many or v - u > 4 * degree - 2:
            record(u, v, many)
    seeded = len(support)
    while True:
        before = len(support)
        for u, v in pairs:
            if (u, v) in support:
                continue
            probes = out[u] & incoming[v]
            if probes:
                record(u, v, bool(cyclic[u, v] & (probes & -probes)))
                continue
            probes = out[v] & incoming[u]
            if probes:
                record(u, v, not (cyclic[u, v] & (probes & -probes)))
        if len(support) == before:
            break
    propagated = len(support) - seeded
    for u in range(size):
        incident = [(min(u, v), max(u, v)) for v in range(size) if v != u]
        unknown = [pair for pair in incident if pair not in support]
        needed = degree - sum(support.get(pair, False) for pair in incident)
        if not propagate_only and needed in (0, len(unknown)):
            for a, b in unknown:
                record(a, b, bool(needed))
    return {pair: support.get(pair) for pair in pairs}, seeded, propagated


def restore_star(size, degree, support):
    """Complete a matching of unknowns and recover the erased site's neighbors."""
    neighbors = [set() for _ in range(size)]
    hidden = set()
    for (u, v), value in support.items():
        if value:
            neighbors[u].add(v)
            neighbors[v].add(u)
        elif value is None:
            hidden.add((u, v))
    endpoints = {u for pair in hidden for u in pair}
    if len(endpoints) != 2 * len(hidden):
        return None
    ambiguous = set()
    def join(u, v):
        neighbors[u].add(v)
        neighbors[v].add(u)
    for u, v in hidden:
        allowed = [bit for bit in (0, 1) if
                   all(degree - 1 <= len(neighbors[x]) + bit <= degree for x in (u, v))]
        assert allowed
        if len(allowed) == 2:
            ambiguous.add((u, v))
        elif allowed == [1]:
            join(u, v)
    unresolved = {u for pair in ambiguous for u in pair}
    contact = next(x for x in range(size) if x not in unresolved and len(neighbors[x]) == degree - 1)
    for u, v in ambiguous:
        if u in neighbors[contact] or v in neighbors[contact] or neighbors[contact] & neighbors[u]:
            join(u, v)
    star = {x for x in range(size) if len(neighbors[x]) == degree - 1}
    assert len(star) == degree
    return neighbors, star


def finish_with_degrees(support, degrees):
    """Complete components of at most three unknown sites using surviving degrees."""
    missing = [set() for _ in degrees]
    residual = list(degrees)
    for (u, v), edge in support.items():
        if edge:
            residual[u] -= 1
            residual[v] -= 1
        elif edge is None:
            missing[u].add(v)
            missing[v].add(u)
    result = support.copy()
    for (u, v), edge in support.items():
        if edge is not None:
            continue
        others = (missing[u] | missing[v]) - {u, v}
        if not others:
            value = residual[u]
            assert value == residual[v]
        else:
            w, = others
            assert missing[w] <= {u, v}
            # Subtracting the third site's residual cancels both other pairs.
            numerator = residual[u] + residual[v] - residual[w]
            assert numerator % 2 == 0
            value = numerator // 2
        assert value in (0, 1)
        result[u, v] = bool(value)
    return result


def controls():
    source = (Path(__file__).resolve().parent.parent /
              "berggren_sixth_moore_deletions_20261202" / "construction_check.py")
    adjacent = run_path(str(source))["classical_adjacency"]
    sites = list(product(range(2), range(5), range(5)))
    random = Random(57)
    full = []
    restored = 0
    for trial in range(100):
        random.shuffle(sites)
        nbr = [{j for j, y in enumerate(sites) if adjacent(x, y)} for x in sites]
        table = cyclic_table(nbr)
        for u, v, w in combinations(range(50), 3):
            pattern = (v in nbr[u], w in nbr[v], w in nbr[u])
            cycle = pattern in ((False, False, True), (True, True, False))
            assert bool(table[u, v] & (1 << w)) == cycle
            assert bool(table[v, w] & (1 << u)) == cycle
            assert bool(table[u, w] & (1 << v)) == cycle
        result, seeds, derived = decode(50, 7, table)
        assert all(bit is None or bit == (v in nbr[u]) for (u, v), bit in result.items())
        full.append((all(bit is not None for bit in result.values()), seeds, derived))
        survivor_table = {pair: witnesses & ((1 << 49) - 1)
                          for pair, witnesses in table.items() if pair[1] < 49}
        partial, _, _ = decode(49, 7, survivor_table, propagate_only=True)
        recovered = restore_star(49, 7, partial)
        surviving = [row - {49} for row in nbr[:49]]
        if recovered is not None:
            assert recovered == (surviving, nbr[49])
            restored += 1

        # Erase a matching of both sorts of ambiguous pairs deliberately.
        exact = {pair: pair[1] in surviving[pair[0]] for pair in survivor_table}
        contacts = sorted(nbr[49])
        for u, v in zip(contacts[::2], contacts[1::2]):
            exact[u, v] = None
        used = set(contacts)
        for (u, v), bit in list(exact.items()):
            if bit and u not in used and v not in used:
                used.update((u, v))
                exact[u, v] = None
        assert restore_star(49, 7, exact) == (surviving, nbr[49])
        # Check degree completion on triangles and on arbitrary induced subgraphs.
        end = 20 + trial % 25
        # Select only surviving pairs, with known/unknown bits in each triple.
        reduced = {(u, v): v in nbr[u] for u, v in combinations(range(end), 2)}
        obscured = {pair: (None if pair[0] // 3 == pair[1] // 3 else bit)
                    for pair, bit in reduced.items()}
        degrees = [sum(v < end for v in nbr[u]) for u in range(end)]
        assert finish_with_degrees(obscured, degrees) == reduced
    assert 1681 * 113 < 500 ** 2
    print("Hoffman–Singleton: exact recoveries on 100 fixed shuffles:",
          sum(done for done, _, _ in full))
    print("Pairs initially classified:", min(x for _, x, _ in full), "to", max(x for _, x, _ in full))
    print("One erased vertex, full graph recovered:", restored, "of 100")
    print("Planted ambiguous pairs of both kinds: all 100 erased stars restored")


if __name__ == "__main__":
    controls()
