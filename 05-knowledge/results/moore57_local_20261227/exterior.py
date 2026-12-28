"""Recover four erased branches from the other 53 without guessing a chart.

Use extend(d, r, tables) with d=57, r=4, and zero-based matching tables on
branches 0..d-r-1. The new branches and slots receive canonical local names.
"""
from itertools import combinations
from local_decode import bits, recover


def extend(d, r, tables):
    q, h = d-1, d-r
    if r < 2 or q <= r*r*(r-1):
        raise ValueError("need r >= 2 and d-1 > r^2(r-1)")
    if set(tables) != set(combinations(range(h), 2)):
        raise ValueError("need all exterior tables")
    n = q*h
    adj = [0]*n
    groups = [((1 << q)-1) << (i*q) for i in range(h)]
    for (i, j), pm in tables.items():
        if sorted(pm) != list(range(q)):
            raise ValueError("not a permutation")
        for a, b in enumerate(pm):
            x, y = q*i+a, q*j+b
            adj[x] |= 1 << y
            adj[y] |= 1 << x
    all_slots = (1 << n)-1
    miss = []
    for x in range(n):
        seen = groups[x//q] | adj[x]
        for y in bits(adj[x]):
            if (seen & adj[y]) != (1 << x):
                return None
            seen |= adj[y]
        miss.append(all_slots ^ seen)

    # Each uncovered edge must generate a unique large clique.
    left = miss[:]
    columns = []
    for x in range(n):
        while left[x]:
            y = (left[x] & -left[x]).bit_length()-1
            common = miss[x] & miss[y]
            if common.bit_count() < h-2:
                return None
            line = (1 << x) | (1 << y)
            for z in bits(common):
                if (common & miss[z]).bit_count() >= h-3:
                    line |= 1 << z
            if line.bit_count() != h:
                return None
            for z in bits(line):
                others = line ^ (1 << z)
                if others & ~left[z]:
                    return None
                left[z] ^= others
            columns.append(line)
    if len(columns) != q*r:
        return None

    # Recover the parallel classes from their common disjoint columns.
    dis = [sum(1 << j for j, b in enumerate(columns) if not a & b)
           for a in columns]
    classes = []
    todo = (1 << (q*r))-1
    while todo:
        i = (todo & -todo).bit_length()-1
        mask = 1 << i
        for j in bits(dis[i]):
            if (dis[i] & dis[j]).bit_count() >= q-2:
                mask |= 1 << j
        if mask.bit_count() != q or mask & ~todo:
            return None
        cls, covered = [], 0
        for j in bits(mask):
            if columns[j] & covered:
                return None
            covered |= columns[j]
            cls.append(columns[j])
        if covered != all_slots:
            return None
        classes.append(cls)
        todo ^= mask

    # Membership in each clique gives the leaf-to-erased-branch tables.
    answer = {key: list(perm) for key, perm in tables.items()}
    for i, cls in enumerate(classes, h):
        labels = [None]*n
        for a, line in enumerate(cls):
            for z in bits(line):
                labels[z] = a
        for j in range(h):
            answer[j, i] = labels[q*j:q*j+q]
    # For column a, identify all whole columns contained in its deficit.
    for i, j in combinations(range(r), 2):
        mapping = []
        for a in classes[i]:
            deficit = all_slots ^ a
            for z in bits(a):
                deficit &= ~adj[z]
            possible = [b for b, col in enumerate(classes[j]) if not col & ~deficit]
            if len(possible) != 1:
                return None
            mapping.append(possible[0])
        if len(set(mapping)) != q:
            return None
        answer[h+i, h+j] = mapping
    result = recover(d, answer)
    return result.tables if result.status == "complete" else None
