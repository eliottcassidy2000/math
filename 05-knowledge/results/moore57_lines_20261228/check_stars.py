"""Check the local criterion, stopped-set constants and field arithmetic."""
from fractions import Fraction
from itertools import combinations


def model(kind):
    groups = [set(range(4 * i, 4 * i + 4)) for i in range(52)]
    nbr = [set() for _ in range(208)]
    for i, j in combinations(range(52), 2):
        for a in groups[i]:
            for b in groups[j]:
                tag = a % 4
                if kind == "twist" and (i, j) == (0, 1) and tag < 2:
                    tag = 1 - tag
                matched = b % 4 == tag
                if kind == "max" and ((j - i) % 52 in (1, 51)):
                    matched = True
                if matched:
                    nbr[a].add(b)
                    nbr[b].add(a)
    return groups, nbr


def selectors(group, nbr):
    private = {a: {a} for a in group}
    for v, near in enumerate(nbr):
        if v not in group:
            c = near & group
            assert c
            if len(c) == 1:
                private[next(iter(c))].add(v)
    return private


def certify(groups, nbr, base):
    priv = selectors(base, nbr)
    clean = [g for g in groups if g != base and g <= set.union(*priv.values())]
    rest = set(range(208)) - set.union(*priv.values())
    k = max((len(nbr[x] & base) for x in rest), default=0)
    tests = clean[:8 + 5 * k] if k else []
    for g in [base] + tests:
        for part in selectors(g, nbr).values():
            assert all(part - {x} <= nbr[x] for x in part)
    ans = {i: part.copy() for i, part in priv.items()}
    for x in rest:
        wins = []
        for i, part in priv.items():
            if sum(nbr[x] & g == g & part for g in tests) >= 7:
                wins.append(i)
        assert len(wins) == 1
        ans[wins[0]].add(x)
    assert {frozenset(p) for p in ans.values()} == {
        frozenset(range(i, 208, 4)) for i in range(4)}
    return 1 + len(tests)


def run():
    for kind in ("plain", "max"):
        groups, nbr = model(kind)
        assert {len(row) for row in nbr} == {51 if kind == "plain" else 57}
        counts = [certify(groups, nbr, g) for g in groups]
        print(kind, "bases", len(counts), "max selector tests", max(counts))
    groups, nbr = model("twist")
    assert all(len(g & row) == (x not in g)
               for x, row in enumerate(nbr) for g in groups)
    bad = {0, 4, 9, 10, 11}
    assert all(not nbr[v] & bad for v in bad)
    assert all(v in selectors(groups[2], nbr)[8] for v in [0, 4])
    print("One swapped matching, independent tips", sorted(bad))
    assert 3*46 - 3*11 == 105 > 104
    assert 147 < Fraction(224*411, 623) < 148
    for s in range(4, 18):
        assert 4*s < 71 and 4*(s-3) < 71
        allowed = [t for t in range(1, 54)
                   if (s-3)*(53+3*t) == 44*t + 3*s*(s-3)]
        assert allowed == [s-3]
        assert (44 * 4 * s * (56 - s)) % 71 != 0
    for a, x, root in [(11, 7, 14), (-4, -8, 56)]:
        assert (-4 + a, 44 + 3*a) == (x, a*x)
        assert (54*x + 62) % 71 == root
    u = -4 * pow(11, -1, 71) % 71
    assert u == 19 and (pow(u, 5, 71), pow(u, 7, 71)) == (45, 57)
    orders = [next(i for i in range(1, 71) if pow(a, i, 71) == 1) for a in (u, -u)]
    assert orders == [35, 70]
    print("Closed sizes 4 through 17, orders", orders)
    print("Unconstrained candidate count after nullspace elimination", 13 * 3**13)


if __name__ == "__main__":
    run()
