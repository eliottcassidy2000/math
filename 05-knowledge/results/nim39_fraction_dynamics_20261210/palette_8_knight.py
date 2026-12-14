"""Exact marked palette counts and ordinary four-line scans of circulants."""
from collections import Counter
from itertools import combinations


def rotate(x):
    return ((x << 1) & 255) | (x >> 7)


def orbit(x):
    out = set()
    while x not in out:
        out.add(x)
        x = rotate(x)
    return out


ORB = {i: orbit(i) for i in range(1, 256) if min(orbit(i)) == i}
CORE = (85, 255)  # orbits, so these are three individual labels
SHORT = (17, 51, 119)
LONG = tuple(i for i in ORB if len(ORB[i]) == 8)
SUBFIELD = sum(1 << (17*i) for i in range(16))
COVER = {(a, b): sum(1 << x for x in {u ^ v for u in ORB[a] for v in ORB[b]})
         for a in ORB for b in ORB}


def labels(reps):
    return set().union(*(ORB[x] for x in reps))


def sums(reps):
    answer = 0
    for i, a in enumerate(reps):
        for b in reps[:i+1]:
            answer |= COVER[a, b]
    return answer


def score(reps):
    """Reachable digits on which a single equivariant partial rule exists."""
    inner = sums(tuple(a for a in reps if a not in LONG))
    outer = sums(reps) & ~SUBFIELD
    return (inner | outer).bit_count()


def scores(reps):
    # Removing an unprotected mark excludes its entire orbit.
    return tuple(score(reps[:i] + reps[i+1:]) for i in range(2, len(reps)))


def best_39():
    for a, b, optimum, count, witness, readings in [
        (1, 4, 240, 48, (17, 1, 21, 23, 39), (244, 240, 240, 256, 240)),
        (3, 3, 208, 64, (17, 51, 119, 1, 7, 23), (248, 256, 248, 208, 208, 216))
    ]:
        outcomes = Counter()
        for shorts in combinations(SHORT, a):
            for longs in combinations(LONG, b):
                reps = CORE + shorts + longs
                if score(reps) == 256:
                    outcomes[min(scores(reps))] += 1
        assert max(outcomes) == optimum and outcomes[optimum] == count
        assert score(CORE + witness) == 256 and scores(CORE + witness) == readings
        print("39: short, long, best, count, witness scores", a, b, optimum, count, readings)


def robust_43():
    fixed = CORE + (17, 119)
    viable = {t for t in combinations(LONG, 3) if score(fixed+t) == 256}
    assert len(viable) == 576
    for t in combinations(LONG, 4):
        if all(v in viable for v in combinations(t, 3)):
            if all(score(CORE + (s,) + t) == 256 for s in (17, 119)):
                yield t


def line_reading(x, n):
    """Parities of ordinary rows, columns, difference and sum diagonals."""
    ans = 0
    for i in range(n):
        for j in range(n):
            if (x >> ((j-i) % n)) & 1:
                ans ^= (1 << i) | (1 << (n+j)) | (1 << (3*n-1+j-i)) | (1 << (4*n-1+i+j))
    return ans


def scan_count(S, h):
    return len(S) - sum((x ^ h) in S and x < (x ^ h) for x in S)


def classifications():
    readings = [line_reading(x, 8) for x in range(256)]
    assert [x for x in range(256) if not readings[x]] == [0, 68]
    optima = list(robust_43())
    assert (19, 31, 61, 127) in optima
    histogram = Counter()
    for t in optima:
        types = sorted(min((x ^ (x >> 4)) & 15 for x in ORB[a]) for a in t)
        assert types == [1, 1, 7, 7]
        S = labels(CORE + (17, 119) + t)
        assert len(S) == 43
        observed = len({readings[x] for x in S})
        assert observed == scan_count(S, 68)
        assert observed + scan_count(S, 187) == 72
        histogram[observed] += 1
    assert histogram == {34: 40, 36: 88, 38: 40}
    print("43: number of stable sets by distinct line readings", dict(histogram))
    for t in ((1, 7, 11, 21), (19, 31, 61, 127), (1, 7, 55, 91)):
        assert t in optima
        print("long reps, distinct scans", t, scan_count(labels(CORE + (17, 119) + t), 68))


# Closed tour from chess_four_line_rank39_knight_probes_20261204/README.md
TOUR = (18, 8, 2, 17, 0, 10, 16, 1, 11, 21, 15, 5, 20, 14, 4, 19,
        9, 3, 13, 7, 22, 12, 6, 23, 38, 55, 61, 51, 57, 40, 25, 35,
        29, 39, 54, 60, 50, 56, 41, 24, 34, 44, 59, 49, 32, 26, 36, 30,
        45, 28, 43, 53, 63, 46, 31, 37, 47, 62, 52, 58, 48, 42, 27, 33)


def knight_check():
    assert sorted(TOUR) == list(range(64))
    useful = []
    for a, b in zip(TOUR, TOUR[1:] + TOUR[:1]):
        i, j = divmod(a, 8)
        k, l = divmod(b, 8)
        assert (i-k)**2 + (j-l)**2 == 5
        if ((68 >> ((j-i) % 8)) ^ (68 >> ((l-k) % 8))) & 1:
            useful.append((a, b))
    assert len(useful) == 32 and (8, 2) in useful
    assert len({(line_reading(x, 8), ((x >> 7) ^ (x >> 2)) & 1)
                for x in range(256)}) == 256
    print("useful tour edges", len(useful), "including 8 to 2")


if __name__ == "__main__":
    assert len(LONG) == 30
    assert [score(CORE + (s,) + LONG) for s in SHORT] == [256, 248, 256]
    best_39()
    classifications()
    knight_check()
