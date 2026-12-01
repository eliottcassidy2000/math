"""Decode Petersen, Hoffman–Singleton, and a Moore quotient on a single tower."""
from collections import Counter
from itertools import combinations
from random import Random


def regular_five():
    return {i: {(i + k) % 5 for k in (1, 2)} for i in range(5)}


def successor(tournament, u):
    first, second = tournament[u]
    return first if second in tournament[first] else second


def encode_arcs(tournament, origin):
    """The origin chooses a calculation chart. All five give identical arrows."""
    cycle = [origin]
    for _ in range(4):
        cycle.append(successor(tournament, cycle[-1]))
    residues = {x*x % 11 for x in range(1, 11)}
    labels = {}
    for i in range(5):
        long_arc = (cycle[i], cycle[(i + 2) % 5])
        short_arc = (cycle[(i - 2) % 5], cycle[(i - 1) % 5])
        labels[long_arc] = pow(4, i, 11)
        labels[short_arc] = -pow(4, i, 11) % 11
    assert set(labels) == {(u, v) for u, targets in tournament.items() for v in targets}
    return {u: {v for v in labels if (labels[v] - labels[u]) % 11 in residues}
            for u in labels}


def order_product(outer):
    sites = [(u, x) for u in outer for x in range(5)]
    return {p: {q for q in sites if q[0] in outer[p[0]] or (q[0] == p[0] and p[1] < q[1])}
            for p in sites}


def decode(outer, ranks):
    """Recover the two graphs and equitable quotient potential on literal sites."""
    high = {u for u in outer if len(outer[u]) == 5}
    low = set(outer) - high
    # The arrow between the two same-shore outneighbors fixes its successor.
    high_arrows = {u: outer[u] & high for u in high}
    high_succ = {u: successor(high_arrows, u) for u in high}
    low_arrows = {u: outer[u] & low for u in low}
    low_succ = {u: successor(low_arrows, u) for u in low}
    root = next(iter(high))
    high_cycle = [root]
    for _ in range(4):
        high_cycle.append(high_succ[high_cycle[-1]])
    partners = []
    for image in low:
        # An anti-isomorphism of R5's takes successor to predecessor.
        low_cycle = [image]
        for _ in range(4):
            low_cycle.append(next(v for v in low if low_succ[v] == low_cycle[-1]))
        mate = dict(zip(high_cycle, low_cycle))
        mate.update(zip(low_cycle, high_cycle))
        if all((v in outer[u]) == (mate[u] in outer[mate[v]]) for u in outer for v in outer):
            partners.append(mate)
    assert len(partners) == 1
    mate, = partners
    position = {u: i for i, u in enumerate(high_cycle)}
    packet = {u: position[u if u in high else mate[u]] for u in outer}
    graph = {v: set() for v in ranks}
    blocks = {v: packet[u] for v, (u, _) in ranks.items()}
    for v, w in combinations(ranks, 2):
        u, x = ranks[v]
        h, y = ranks[w]
        if u == h:
            step = 1 if u in high else 2
            edge = (x - y) % 5 in (step, 5 - step)
        elif (u in high) == (h in high):
            edge = False
        else:
            offset = 2 * (packet[u] - packet[h])**2 % 5
            edge = ((y - x) if u in high else (x - y)) % 5 == offset
        if edge:
            graph[v].add(w)
            graph[w].add(v)
    matrix = {v: {w: (2 if v == w else 1 if blocks[v] != blocks[w] else
                       5 if w in graph[v] else 0) for w in graph} for v in graph}
    return graph, matrix, blocks


def recover_product(T):
    # Two vertices lie in the same fibre iff no directed triangle contains both.
    incoming = {u: {v for v in T if u in T[v]} for u in T}
    joined = {u: {v for v in T[u] if not (T[v] & incoming[u])} for u in T}
    fibres = {frozenset({u} | joined[u] | {v for v in T if u in joined[v]}) for u in T}
    assert len(fibres) == 10 and all(len(s) == 5 for s in fibres)
    assert sum(map(len, fibres)) == len(set.union(*(set(s) for s in fibres))) == len(T)
    outer = {f: {g for g in fibres if g != f and g <= T[next(iter(f))]} for f in fibres}
    ranks = {v: (f, 4 - len(T[v] & f)) for f in fibres for v in f}
    return decode(outer, ranks)


def check_moore(graph, degree):
    assert all(len(n) == degree for n in graph.values())
    assert all(len(graph[u] & graph[v]) + (v in graph[u]) == 1
               for u, v in combinations(graph, 2))


def main():
    ground = regular_five()
    outer = encode_arcs(ground, 0)
    assert all(encode_arcs(ground, i) == outer for i in ground)
    petersen = {e: {f for f in outer if set(e).isdisjoint(f)} for e in outer}
    check_moore(petersen, 3)
    T = order_product(outer)
    graph, B, packet = recover_product(T)
    check_moore(graph, 7)
    histogram = Counter()
    commutator_norm = 0
    for v in T:
        assert sum(B[v].values()) == 57
        for w in T:
            assert sum(B[v][k]*B[k][w] for k in T) + B[v][w] == 65 + 56*(v == w)
            delta = sum(B[v][k] for k in graph[w]) - sum(B[w][k] for k in graph[v])
            commutator_norm += delta**2
        residual = [B[v][w] - (w in graph[v]) for w in T]
        assert min(residual) >= 0 and sum(residual) == 50
        histogram[tuple(sorted(Counter(residual).items()))] += 1
    assert commutator_norm == 30000
    assert list(histogram.items()) == [(((0,10),(1,36),(2,1),(4,3)),50)]
    for g in set(packet.values()):
        sub = {v: {w for w in graph[v] if packet[w] == g} for v in T if packet[v] == g}
        check_moore(sub, 3)
    rng = Random(57)
    labels = list(range(50))
    rng.shuffle(labels)
    perm = dict(zip(T, labels))
    relabeled = {perm[v]: {perm[w] for w in n} for v,n in T.items()}
    H2, B2, _ = recover_product(relabeled)
    assert all(H2[perm[v]] == {perm[w] for w in graph[v]} for v in T)
    assert all(B[v][w] == B2[perm[v]][perm[w]] for v in T for w in T)
    print("5 sites -> 10 arcs (Petersen) -> 50 product sites (Hoffman–Singleton).")
    print("Five induced Petersen packets, quotient row sum 57, all 2500 quadratic entries pass.")
    print("Squared commutator norm 30000. Each private-neighbor row has 2 own, 12 inner, 36 outer.")
    print("Unmarked decoding survives a common random relabeling of the 50 sites.")


if __name__ == "__main__":
    main()
