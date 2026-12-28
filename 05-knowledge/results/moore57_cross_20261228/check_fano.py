"""Check the signed schedule, then reconstruct actual scaled stars and completions."""
from itertools import combinations
from math import comb
from fano import (schedule, dictionary, row_pairs, observations, inverse, after,
                  full_stars, projections, recover)
from check_decode import hs, table


def check_schedule(n):
    charts = schedule(n)
    m = set().union(*charts)
    seen = 0
    rows = 0
    assert len(charts) == 3*n and len(m) == 4*n
    for y in [1] + sorted(m):
        v = m - {y}
        lookup = dictionary(charts, y)
        assert len(lookup[1]) == len(v)*(len(v)+1)+1
        seen += len(lookup[1])-1
        # Synthetic injective destination lists, with and without cancellations.
        for step in (1, 4, 13, 28, 55):
            left = {(d, y): [(i+j) % 56 for j in range(56)] for i, d in enumerate(sorted(v))}
            right = {k: [(z+step) % 56 for z in w] for k, w in left.items()}
            for a in range(56):
                data = observations(left, right, charts, y, a, 56)
                f, g = row_pairs(data, lookup, v, 56)
                assert all((f[d], g[d]) == (left[d, y][a], right[d, y][a]) for d in v)
                rows += 1
        try:
            row_pairs({i: [0]*55 for i in lookup[0]}, lookup, v, 56)
        except ValueError:
            pass
        else:
            raise AssertionError("all-zero input accepted")
    print("charts", 3*n, "stars", 4*n, "signed differences", seen, "synthetic rows", rows)


def gauge(p):
    # Old slots as functions of new slots. Center 1 to 0,2 becomes identity.
    a = [list(range(6)) for _ in range(7)]
    a[0], a[2] = inverse(p[0, 1]), p[1, 2]
    return {(i, j): after(inverse(a[j]), after(v, a[i])) for (i, j), v in p.items()}


def small():
    g = hs()
    cases = 0
    for root in range(50):
        orig = gauge(table(g, root))
        assert orig[0, 1] == orig[1, 2] == list(range(6))
        for sel in combinations(range(3, 7), 3):
            f, h = projections(orig, sel, 7)
            known = full_stars(f, h, sel, 7)
            assert known == {k: v for k, v in orig.items() if set(k) & set(sel)}
            result = recover(7, known)
            assert result.status == "complete" and result.tables == orig
            cases += 1
    print("Hoffman-Singleton rooted charts and selections", cases)


if __name__ == "__main__":
    assert comb(57, 4) == 395010 and 21*55 == 1155
    check_schedule(7)
    check_schedule(4)
    small()
