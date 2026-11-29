"""The 11 cyclic-face packets and their unique Petersen completions in Paley(11)."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from monster_clock import projective_model

Q = {1, 3, 4, 5, 9}
ARCS = [(a, (a+d) % 11) for a in range(11) for d in sorted(Q)]


def triangle(a, b):
    return frozenset((a + i*(b-a)) % 11 for i in (8, 9, 10))


def is_cycle(t):
    a, b, c = t
    return len({(step % 11) in Q for step in (b-a, c-b, a-c)}) == 1


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def pentagons(neighbors):
    # Start at the smallest site and run toward the smaller of its two neighbors.
    for a, na in enumerate(neighbors):
        higher = ~((1 << (a+1)) - 1)
        for b in members(na & higher):
            nb = neighbors[b]
            for c in members(nb & ~na & higher):
                nc = neighbors[c]
                for d in members(nc & ~(na | nb) & higher):
                    ends = na & neighbors[d] & ~(nb | nc)
                    for e in members(ends & ~((1 << (b+1)) - 1)):
                        yield (a, b, c, d, e)


def completions(p, neighbors):
    # The spoke at site i must have exactly that one neighbor on the pentagon.
    spokes = []
    for i, a in enumerate(p):
        mask = neighbors[a]
        for j, b in enumerate(p):
            if j != i:
                mask &= ~neighbors[b]
        spokes.append(mask)

    def extend(w):
        i = len(w)
        if i == 5:
            yield p + w
            return
        mask = spokes[i]
        for j, v in enumerate(w):
            mask &= neighbors[v] if i-j in (2, 3) else ~neighbors[v]
        for v in members(mask):
            yield from extend(w+(v,))

    yield from extend(())


def verify(census):
    faces = projective_model()
    images = Counter(frozenset(11 if x == 11 else (x+a) % 11 for x in f)
                     for a in range(11) for f in faces)
    assert len(images) == 220 and set(images.values()) == {1}
    triples = [frozenset(t) for t in combinations(range(11), 3) if is_cycle(t)]
    assert len(triples) == 55 and set(triples) == {triangle(a,b) for a,b in ARCS}
    idx = {f: i for i, f in enumerate(triples)}
    neighbors = [sum(1 << j for j, g in enumerate(triples) if f.isdisjoint(g))
                 for f in triples]
    owners = {idx[triangle(a,b)]: b for a,b in ARCS}
    packets = [{idx[triangle(x,y)] for x,y in ARCS if a in (x,y)} for a in range(11)]
    assert {f for f in faces if 11 not in f and is_cycle(f)} == {
        triples[i] for i in range(55) if owners[i] == 0}
    assert all(packets[a] & packets[b] == {idx[triangle(a,b)]} for a,b in ARCS)
    base = tuple(idx[frozenset(t)] for t in
                 [(3,6,10),(1,2,7),(4,6,8),(2,5,10),(7,8,9)])
    assert all((neighbors[v] >> base[j] & 1) == ((i-j) % 5 in (1,4))
               for i,v in enumerate(base) for j in range(5))
    result = list(completions(base, neighbors))
    assert len(result) == 1 and set(result[0]) == packets[0]
    print('Triples partitioned by 11 spheres:',len(images),
          '| cyclic triangles:',len(triples),'| Petersen packets:',len(packets))
    # All affine-equivariant seeds. On two free 5-orbits a Petersen rotation
    # induces two pentagons of different steps and a single matching orbit.
    rotation = [pow(4, j, 11) for j in range(5)]

    def offsets(f, g):
        return {j for j, d in enumerate(rotation) if f.isdisjoint(x*d % 11 for x in g)}

    good = []
    for t in triples:
        s = frozenset((x-1) % 11 for x in t)
        incoming, outgoing = offsets(s,s), offsets(t,t)
        if (len(incoming) == len(outgoing) == 2 and incoming != outgoing
                and len(offsets(s,t)) == 1):
            good.append(tuple(sorted(t)))
    assert good == [(2,3,4),(8,9,10)]
    print('All affine Petersen seeds:', good)
    if census:
        seen, total = 0, 0
        occupancy = Counter()
        for p in pentagons(neighbors):
            seen += 1
            for copy in completions(p, neighbors):
                total += 1
                occupancy[tuple(sorted(Counter(owners[i] for i in copy).values()))] += 1
        assert all(n % 12 == 0 for n in occupancy.values())  # 12 pentagons per Petersen
        fewest = min(map(len, occupancy))
        narrow = {k:n//12 for k,n in occupancy.items() if len(k) == fewest}
        assert (seen, total//12, fewest) == (35816, 18172, 4)
        assert narrow == {(1,2,3,4):110, (1,1,4,4):165}
        print('All pentagons:', seen, '| all Petersens:', total//12,
              '| minimum number of incoming packets:', fewest, narrow)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--all', action='store_true', help='also enumerate all induced Petersens')
    verify(parser.parse_args().all)
