"""Recover a labelled candidate from matching tables, using only STARS.md.

Call recover(d, tables). A key (i,j), 0 <= i < j < d, stores the list
of target slots for slots 0,...,d-2 of branch i. Partial input is allowed
at the table level. Optional extra edges are pairs of leaf IDs i*(d-1)+slot. For a 15-star threshold conclusion the input keys
must be exactly the tables incident to the selected branches.
"""
from dataclasses import dataclass
from itertools import combinations
from math import comb


@dataclass
class Result:
    status: str
    excess: int | None
    rounds: int
    by_singleton: int
    by_capacity: int
    tables: dict | None = None


def bits(z):
    while z:
        bit = z & -z
        yield bit.bit_length()-1
        z ^= bit


def recover(d, tables, extra=()):
    if d < 2:
        raise ValueError("degree must be at least two")
    n, num = d-1, d*(d-1)
    # Leaves 0..num-1, then d parents and the root.
    root = num+d
    leaves = (1 << num)-1
    bit = [1 << x for x in range(root+1)]
    group = [((1 << n)-1) << (i*n) for i in range(d)]
    N = [0]*(root+1)
    occupied = [1 << (x//n) for x in range(num)]
    excess, rounds, single, capacity = None, 0, 0, 0

    def finish(status, ans=None):
        return Result(status, excess, rounds, single, capacity, ans)

    def edge(x, y):
        N[x] |= bit[y]
        N[y] |= bit[x]

    def fill(x, y):
        i, j = x//n, y//n
        if occupied[x] & (1 << j) or occupied[y] & (1 << i):
            return False
        occupied[x] |= 1 << j
        occupied[y] |= 1 << i
        edge(x, y)
        return True

    for i in range(d):
        edge(num+i, root)
        for x in range(n*i, n*i+n):
            edge(x, num+i)
    for (i, j), perm in tables.items():
        if not 0 <= i < j < d or sorted(perm) != list(range(n)):
            raise ValueError("expected increasing branch indices and a permutation")
        for x, y in enumerate(perm):
            if not fill(i*n+x, j*n+y):
                raise ValueError("matching conflicts with an earlier input")

    for x, y in extra:
        if not (0 <= x < num and 0 <= y < num and fill(x, y)):
            raise ValueError("invalid extra leaf edge")
    stars = {i for i in range(d)
             if all((min(i, j), max(i, j)) in tables for j in range(d) if i != j)}
    certified = not extra and d == 57 and len(stars) == 15 and len(tables) == comb(57, 2)-comb(42, 2)
    all_branches = (1 << d)-1
    while True:
        # Test girth before every round, including the last one.
        adj = [list(bits(row)) for row in N]
        near = []
        for x, row in enumerate(adj):
            mask = bit[x] | N[x]
            for y in row:
                if (mask & N[y]) != bit[x]:
                    return finish("impossible")
                mask |= N[y]
            near.append(mask)
        need = [d-m.bit_count() for m in occupied]
        if not any(need):
            # Full degree + girth on d^2+1 vertices. Also check every closed ball.
            if any(mask.bit_count() != root+1 for mask in near):
                return finish("impossible")
            ans = {(i, j): [((N[i*n+a] & group[j]).bit_length()-1) % n
                            for a in range(n)] for i, j in combinations(range(d), 2)}
            return finish("complete", ans)

        settled = sum(bit[x] for x, k in enumerate(need) if not k)
        free = [0]*d
        for y, flags in enumerate(occupied):
            for i in bits(all_branches ^ flags):
                free[i] |= bit[y]
        known = [N[y] & settled for y in range(num)]
        counts = [m.bit_count() for m in known]
        slots = candidates = 0
        max_count = max(counts)
        unique, force = set(), set()
        for x, k in enumerate(need):
            if not k:
                continue
            forbidden = near[x]
            for y in adj[x]:
                forbidden |= near[y]
            allowed = free[x//n] & leaves & ~forbidden
            slots += k
            for j in bits(all_branches ^ occupied[x]):
                opts = allowed & group[j]
                if not opts:
                    return finish("impossible")
                candidates += opts.bit_count()
                if not opts & (opts-1):
                    y = opts.bit_length()-1
                    unique.add((min(x, y), max(x, y)))
                elif k <= max_count:
                    for y in bits(opts):
                        if counts[y] >= k and (known[y] & ~near[x]).bit_count() >= k:
                            force.add((min(x, y), max(x, y)))

        if excess is None:
            assert (candidates-slots) % 2 == 0
            excess = (candidates-slots)//2
        if not (unique or force):
            if certified and excess < 18780:
                return finish("impossible")
            return finish("stalled")
        for x, y in unique | force:
            if not fill(x, y):
                return finish("impossible")
        rounds += 1
        single += len(unique)
        capacity += len(force-unique)
