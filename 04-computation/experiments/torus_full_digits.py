"""Certify 65 ordinary selector residues sharing one complementary-end reading.

Only two-cover endpoint incidences of the four fixed letters are used.
The common factors g,f are inputs from ORDINAL_SELECTOR.md.
"""
from collections import defaultdict
from itertools import permutations
from math import gcd

G = 65
C = ((2, 20, 9, 35, 77, 23, 47), (2, 20, 33, 7, 45, 75, 31))
N = 114
Q0 = 6226859080225318103449853042817627884
F0 = 976 << N
L, R = 999424, 30420


def transpose(rows):
    return tuple(sum(((rows[i] >> j) & 1) << i for i in range(7))
                 for j in range(7))


def incidences(rows):
    # At each of seven cuts the second part is nonempty and has a start.
    # Reverse the whole arc set to obtain first-part ending incidences.
    assert all(0 <= x < 128 and not (x >> i) & 1 for i, x in enumerate(rows))
    assert all(((rows[i] >> j) ^ (rows[j] >> i)) & 1
               for j in range(7) for i in range(j))
    ans = [0]*7
    for order in permutations(range(7)):
        for k in range(7):
            if all((rows[order[i-1]] >> order[i]) & 1 for i in range(1, 7) if i != k):
                ans[order[k]] += 1
    assert sum(ans) == 976-G
    return ans


def letters():
    out = defaultdict(dict)
    for i, rows in enumerate(C + tuple(map(transpose, C))):
        start, end = incidences(rows), incidences(transpose(rows))
        for m in range(128):
            p = sum(v for j, v in enumerate(start) if (m >> j) & 1)
            q = sum(v for j, v in enumerate(end) if not (m >> j) & 1)
            out[q].setdefault(p, (i, m))
            if (i, m) in ((0, 17), (1, 33)):
                assert (p, q) == (206, 570)
    assert len(out) == 180 and sum(map(len, out.values())) == 224
    return out


def singleton(n, x):
    assert 0 <= x < 1 << n
    p = 0
    for j in range(n):
        p = 2*p + (1-((x >> j) & 1))
    return 1, 1 << n, p, x


def join(a, b):
    g, f, p, q = a
    h, t, r, s = b
    return g*h, f*t, p*t+g*r, q*h+f*s


def collect(table, target):
    out = defaultdict(list)
    for i in range(N+1):
        x = target*pow(G, -1, 1 << i) % (1 << i)
        y, qc = divmod((target-G*x) >> i, 976)
        if not 0 <= y < (1 << (N-i)):
            continue
        for pc, (k, m) in table.get(qc, {}).items():
            a = singleton(i, x)
            b = singleton(N-i, y)
            c = (G, 976, pc, qc)
            g, f, p, q = join(join(a, c), b)
            assert (g, f, p, q) == join(a, join(c, b))
            assert (g, f, q) == (G, F0, target)
            out[p % G].append((p, i, k, m, x, y))
    return out


def main():
    table = letters()
    raw = collect(table, Q0)
    assert sum(map(len, raw.values())) == 83
    assert set(raw) == set(range(G))
    print("compact, residues and distinct descriptions", len(raw), sum(map(len, raw.values())))
    # Deterministic choice of one physical word per residue.
    chosen = [raw[j][0][0] for j in range(G)]
    print("description for residue zero (P, i, core, tag, x, y)", raw[0][0])
    # A hostile control changes the common complementary reading by one.
    near = collect(table, Q0+1)
    assert len(near) < G
    print("residues after increasing Q by one", len(near))
    padded = [join(join(singleton(8, 212), (G, F0, p, Q0)),
                   singleton(23, 4205917)) for p in chosen]
    _, f, _, q = padded[0]
    assert f == 976 << 145 and q == 21825792319529368814057348099337782935804125652
    assert all((a, b, d) == (G, f, q) for a, b, c, d in padded)
    assert {p % G for _, _, p, _ in padded} == set(range(G))
    assert (f-G) % 37 == q % 37 == (q-R) % 256 == 0
    assert ((L-G)*q-R*(f-G)) % 1597 == 0
    assert 212 % 2 == 0 and 4205917 >> 22 == 1
    print("padded (g, f, Q)", G, f, q)
    # Full support for one and two digits, and a singular multiplier.
    for bank in ([(G, F0, p, Q0) for p in chosen], padded):
        f = bank[0][1]
        assert gcd(G, f) == 1
        pairs = [join(a, b) for a in bank for b in bank]
        assert len({(a, b, d) for a, b, c, d in pairs}) == 1
        slopes = {c*pow(b, -1, G**2) % (G**2) for a, b, c, d in pairs}
        assert len(slopes) == G**2
        assert len({5*h % G**2 for h in slopes}) == G**2//5
        print("two-digit residues, unit and multiplier five", len(slopes), G**2//5)
    # Short algebraic alternative with no variable tag masks.
    a, b = singleton(12, 976), singleton(12, 65)
    c = (G, 976, 911, 0)
    assert join(a, c)[3] == join(c, b)[3]
    assert (join(a, c)[2]-join(c, b)[2]) % G == 7
    print("tag-free sliding increment modulo 65", 7)


if __name__ == "__main__":
    main()
