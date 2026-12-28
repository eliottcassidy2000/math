"""Exact signless schedule and inverse-row controls."""
from itertools import combinations
from unsigned import schedule, support_code, statistics
from fano import inverse, after, projections
from check_decode import hs, table


def binary():
    charts = schedule()
    total = 0
    for y in (1, *range(3, 57)):
        vis, dec = support_code(y)
        m = 54 - (y != 1)
        assert len(dec) == 1 + m + m*(m-1)//2
        for mask, v in dec.items():
            assert y not in v
            assert mask == sum((len(set(v).intersection(charts[i])) % 2) << i for i in vis)
        total += len(dec)
    print("29 quartets, 55 loss patterns, distinct binary supports checked", total)


def small():
    n = 6
    g = hs()
    count = 0
    for root in range(50):
        p = table(g, root)
        def arc(i, j):
            return p[i, j] if i < j else inverse(p[j, i])
        for center in range(7):
            for a, c in combinations([i for i in range(7) if i != center], 2):
                names = [a, center, c] + [i for i in range(7) if i not in (a, center, c)]
                gauge = [arc(center, a), list(range(n)), arc(center, c)] + [list(range(n))]*4
                t = {(i, j): after(inverse(gauge[j]), after(arc(names[i], names[j]), gauge[i]))
                     for i, j in combinations(range(7), 2)}
                labels = range(3, 7)
                l, r = projections(t, labels, 7)
                data = {}
                for y in (1, *labels):
                    for u in range(n):
                        data[y, u] = [tuple(d for d in labels if d != y and
                                           b in (l[d, y][u], r[d, y][u])) for b in range(n)]
                weights, transposed, agreements = statistics(data, n)
                P = t[0, 2]
                assert transposed == {v for v in range(n) if P[P[v]] == v}
                for d in labels:
                    sig = after(inverse(t[2, d]), t[0, d])
                    assert agreements[d] == sum(sig[v] == P[P[v]] for v in range(n))
                for (b, d, e), z in weights.items():
                    assert z == ((t[d, e][t[0, d][b]] == t[2, e][b]) +
                                 (t[d, e][t[2, d][b]] == t[0, e][b]))
                count += 1
    print("Hoffman-Singleton root, center and endpoint triples", count)


if __name__ == "__main__":
    binary()
    small()
