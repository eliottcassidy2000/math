"""Reproduce the twelve-slot histogram decoder and the sharp linear lower bounds."""
from collections import Counter, defaultdict
from itertools import product
from math import factorial, prod


def simplex(s):
    for x in range(s + 1):
        for y in range(s - x + 1):
            for z in range(s - x - y + 1):
                yield x, y, z


def reads(q):
    x, y, z = q
    return x + y, x + z, y + z


def digits(q):
    a, b, c = reads(q)
    return b % 10, (2*a + b - c) % 10


def decode(s, p, q, bit):
    for x in range(p + 1):
        y, z = (q - 3*x) % 10, p - x
        if y <= s-p and (4*(y+z) - (x+y) >= 10) == bit:
            yield x, y, z


def test_decoder():
    count = 0
    for endpoint in product(range(2), repeat=3):
        s = (12 - sum(endpoint)) // 2
        for q in simplex(s):
            a, _, c = reads(q)
            bit = 4*c - a >= 10
            assert list(decode(s, *digits(q), bit)) == [q]
            count += 1
    assert count == 455
    print("12-slot histograms", count)


# Four-place strings have slack last.  Each row gives a pair, an even
# difference pair, and a triple for the given projective type.
WITNESSES = {
    "0014": ("0002 0020", "0002 0020", "0004 0022 0040"),
    "0113": ("0004 0220", "0004 0220", "0114 0330 5001"),
    "1112": ("0003 1110", "0006 2220", "0006 1113 2220"),
    "1144": ("0011 1100", "0022 2200", "0022 1111 2200"),
    "1234": ("0013 3100", "0042 2400", "0043 2401 3130"),
}


def shape(w):
    return min("".join(map(str, sorted(t*a % 5 for a in w))) for t in range(1, 5))


def signature(v, w):
    parity = tuple((a - v[-1]) % 2 for a in v[:3])
    residue = min(tuple((a + t*b) % 5 for a, b in zip(v, w)) for t in range(5))
    return parity, residue


def check_lines():
    types = Counter()
    maximum = {s: Counter() for s in (3, 4, 6, 7)}
    for w in product(range(5), repeat=4):
        if sum(w) % 5 or next((a for a in w if a), 0) != 1:
            continue
        kinds = shape(w)
        types[kinds] += 1
        for s in maximum:
            buckets = Counter(signature(q + (s-sum(q),), w) for q in simplex(s))
            worst = max(buckets.values())
            maximum[s][worst] += 1
            assert (s != 6 or (worst == 2) == (kinds == "1234"))
    assert types == {"0014": 6, "0113": 12, "1112": 4, "1144": 3, "1234": 6}
    assert maximum == {3: {1: 18, 2: 13}, 4: {2: 22, 3: 9},
                       6: {2: 6, 3: 16, 4: 9}, 7: {3: 22, 4: 9}}
    for label, row in WITNESSES.items():
        w = tuple(map(int, label))
        for col, (entries, s) in enumerate(zip(row, (4, 6, 7))):
            group = [tuple(map(int, v)) for v in entries.split()]
            assert len(set(group)) == (2, 2, 3)[col]
            assert len(set(map(sum, group))) == 1 and sum(group[0]) <= s
            assert len({signature(v, w) for v in group}) == 1
            if col == 1:
                assert len({tuple(x % 2 for x in v) for v in group}) == 1
    print("projective types", dict(types))
    for s, counts in maximum.items():
        print("s", s, "worst fiber size -> number of lines", dict(counts))


def check_adaptive():
    first = defaultdict(list)
    for q in simplex(5):
        a, b, c = reads(q)
        p = (2*a + b) % 10
        first[p].append((2*b - c if 4 <= p <= 7 else 2*b + c) % 10)
    rows = ["".join(map(str, sorted(first[i]))) for i in range(10)]
    assert rows == ["015689", "23679", "01678", "12489", "13478",
                    "012459", "023457", "013568", "024579", "035678"]
    assert sum(map(len, rows)) == 56 and all(len(set(w)) == len(w) for w in rows)
    subset = [q for q in simplex(6) if q[0] % 2 == q[1] % 2 == q[2] % 2]
    assert len(subset) == 24
    counts = {(0, 0, 0): (24, 0, 0, 0, 0), (0, 0, 1): (10, 4, 6, 1, 3),
              (0, 1, 1): (4, 4, 8, 0, 8), (0, 1, 2): (6, 3, 5, 5, 5),
              (0, 1, 4): (8, 3, 5, 5, 3), (1, 2, 3): (5, 5, 5, 5, 4)}
    for h in product(range(5), repeat=3):
        fibers = defaultdict(list)
        for q in subset:
            fibers[sum(a*b for a, b in zip(h, q)) % 5].append(q)
        if h in counts:
            assert tuple(len(fibers[k]) for k in range(5)) == counts[h]
        if max(map(len, fibers.values())) > 5:
            continue
        assert any(
            all(len({sum(a*b for a, b in zip(w, q)) % 5 for q in group}) < len(group)
                for w in product(range(5), repeat=3))
            for group in fibers.values()
        )
    print("adaptive second digits", rows, "obstructed first forms", 5**3)


def check_thresholds():
    buckets = defaultdict(list)
    for q in simplex(6):
        buckets[digits(q)].append(q)
    assert Counter(map(len, buckets.values())) == {1: 40, 2: 22}
    pairs = [(reads(a), reads(b)) for group in buckets.values()
             if len(group) == 2 for a, b in [group]]
    assert len({digits(q) for q in simplex(3)}) == 20
    successes = {}
    for coef in product(range(-5, 6), repeat=3):
        if sum(map(abs, coef)) > 5:
            continue

        def value(v):
            return sum(a*b for a, b in zip(v, coef))

        low = max(min(value(a), value(b)) for a, b in pairs) + 1
        high = min(max(value(a), value(b)) for a, b in pairs)
        if low <= high:
            successes[coef] = (low, high)
    assert successes == {(-4, 0, -1): (-15, -14), (-1, 0, 4): (9, 10),
                         (1, 0, -4): (-9, -8), (4, 0, 1): (15, 16)}
    print("successful comparisons through coefficient sum 5", successes)


def check_query_budget():
    """The extra query is triggered from the endpoint and the two read digits."""
    rows = list(simplex(6))
    weights = [factorial(12) // prod(factorial(2*i) for i in q + (6-sum(q),))
               for q in rows]
    assert sum(weights) == 2**21 + 2**11
    reports = defaultdict(list)
    for idx, (x, y, z) in enumerate(rows):
        a = (x + 2*y + 3*z) % 10
        if a in (9, 0):
            b = y + 5*z
        elif 1 <= a <= 3:
            b = 5*y + z
        elif 4 <= a <= 7:
            b = y - 3*z
        else:
            b = y - z
        reports[a, b % 10].append(idx)
    extra = {key: group for key, group in reports.items() if len(group) > 1}
    assert set(extra) == {(0, 0), (0, 5), (2, 0), (4, 8),
                          (6, 0), (8, 4), (8, 9)}
    for group in extra.values():
        assert len(group) == len({sum(rows[i][:2]) >= 3 for i in group}) == 2
    witness = sum(weights[i] for group in extra.values() for i in group)
    assert witness == 30826

    forms = [[(a*x + b*y + c*z) % 10 for x, y, z in rows]
             for a, b, c in product(range(10), repeat=3) if (a+b+c) % 2 == 0]
    assert len(forms) == 500

    def unresolved(group, second):
        sizes = [0] * 10
        for i in group:
            sizes[second[i]] += 1
        return sum(weights[i] for i in group if sizes[second[i]] > 1)

    def cost(first):
        groups = defaultdict(list)
        for i, a in enumerate(first):
            groups[a].append(i)
        return sum(min(unresolved(group, second) for second in forms)
                   for group in groups.values())

    costs = Counter(cost(first) for first in forms)
    assert min(costs) == witness and costs[witness] == 48
    print("minimum marked words needing another query", witness, "of", 4**12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    test_decoder()
    check_lines()
    check_adaptive()
    check_thresholds()
    check_query_budget()
