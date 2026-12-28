"""Signless observation schedule and statistics. See UNSIGNED.md."""
from itertools import combinations


def schedule():
    # Eligible branches 3..56, A,B,C = 0,1,2.
    edges = [(i, 13 + (i + j) % 13) for i in range(13) for j in (0, 1, 3, 9)]
    return [tuple(d for d, e in enumerate(edges, 3) if v in e) for v in range(26)] + [
        (3, 4, 5, 55), (6, 7, 8, 56), (9, 10, 55, 56)]


def support_code(y):
    """Returns visible chart indices and a mask-to-set lookup for branch y."""
    charts = schedule()
    visible = [i for i, q in enumerate(charts) if y not in q]
    codes = {d: sum(1 << i for i in visible if d in charts[i])
             for d in range(3, 57) if d != y}
    dec = {0: ()}
    for d, x in codes.items():
        if x in dec:
            raise ValueError("singleton collision")
        dec[x] = (d,)
    for d, e in combinations(codes, 2):
        x = codes[d] ^ codes[e]
        if x in dec:
            raise ValueError("pair collision")
        dec[x] = (d, e)
    return visible, dec


def statistics(supports, n=56):
    """supports[y,a] lists S((y,a),t) as sorted tuples in slot order.

    Return the endpoint pentagon counts by (t,d,e), the transposed slots
    on the anchor triangle, and the inverse agreements by fourth branch.
    """
    eligible = range(3, n+1)
    pent = {(t, d, e): 2 for d, e in combinations(eligible, 2) for t in range(n)}
    transposed = set()
    agreements = dict.fromkeys(eligible, 0)
    for (y, a), row in supports.items():
        hits = 0
        for t, v in enumerate(row):
            if len(v) == 2:
                pent[t, v[0], v[1]] -= 1
                hits += 1
        if y == 1:
            if hits == n-2:
                transposed.add(a)
            elif hits != n-3:
                raise ValueError("invalid center intersection")
        else:
            if hits not in (n-5, n-4):
                raise ValueError("invalid branch intersection")
            agreements[y] += hits - (n-5)
    if min(pent.values()) < 0 or len(transposed) + sum(agreements.values()) != n:
        raise ValueError("failed return law")
    return pent, transposed, agreements
