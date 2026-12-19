"""Exact local checks for the two wheel sources and the first prime extension."""
from itertools import combinations
from math import gcd, isqrt


def require(test, data):
    if not test:
        raise ValueError(data)


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n) + 1))


def fold(row):
    return [abs(x - y) for x, y in zip(row, row[1:])]


def wheel(q, r):
    w = 3*q*r
    a = [i for i in range(w) if gcd(i, w) == 1]
    g = fold(a + [w+1])
    size = len(g)
    sources = [i for i, v in enumerate(g) if v == 5]
    require(len(sources) == 2, (q, r, sources))
    T = 2*(q//3)
    for t in range(1, T+2):
        g = fold(g + g[:1])
        if t == 1:
            pairs = sorted((g[(a+T-1) % size], g[(a+T) % size]) for a in sources)
            pair = {2: (4, 4), 4: (2, 2)}.get(r-q, (2, 1))
            require(pairs == [(1, 1), pair], (q, r, pairs))
        if t < 3:
            continue
        B = 2 << bin(t).count('1')
        hot = {i: v for i, v in enumerate(g) if v >= 2}
        if t < T:
            want = {(a-j) % size: 3 for a in sources
                    for j in range(t+1) if j & ~t == 0}
            require(hot == want and len(hot) == B, (q, r, t, hot, want))
        else:
            twos = 0 if r-q == 2 else (4 if r-q == 4 and t > T else 2)
            threes = B - (2 if t == T else 4)
            require(sorted(hot.values()) == [2]*twos + [3]*threes,
                    (q, r, t, hot))


def reflect(a):
    return tuple(a[-1]-v for v in reversed(a))


def normalize(a):
    return tuple(v-a[0] for v in a)


def possible(a):
    return all(len({x % p for x in a}) < p for p in (3, 5, 7))


def apex(a):
    g = [v//2 for v in fold(a)]
    while len(g) > 1:
        g = fold(g)
    return g[0]


def block(t, d):
    ans = []
    for phase in range(2):
        a = [0]
        for i in range(t+1+d):
            a.append(a[-1] + 2*(1 + ((i+phase) % 2)))
        for cuts in combinations(range(1, len(a)-1), d):
            b = tuple(x for i, x in enumerate(a) if i not in cuts)
            if possible(b) and apex(b) >= 2:
                ans.append((b, apex(b)))
    return ans


def examples(a, p):
    actual = tuple(i for i in range(a[-1]+1) if prime(p+i))
    require(actual == a, (a, p, actual))


def edge(g):
    s = 0
    while g:
        s += g[-1]
        g = fold(g)
    return s


def main():
    pairs = list(combinations([q for q in range(17, 74) if prime(q)], 2))
    for q, r in pairs:
        wheel(q, r)
    print("Exact cyclic wheel pairs", len(pairs))
    A = (0, 2, 12, 14, 18, 20, 24)
    B = (0, 2, 8, 12, 14, 18, 20, 30)
    C = (0, 12, 14, 18, 20, 24, 30, 32)
    E = (0, 2, 6, 20, 24, 26, 30, 32)
    for a, p in [(A, 3153569), (reflect(A), 1155607), (B, 5639),
                 (C, 45002579), (E, 10627007)]:
        examples(a, p)
    for j in range(7):
        a = [0]
        for i in range(-j, 7-j):
            a.append(a[-1]+2*(5 if i == 0 else 2-i % 2))
        require(len({v % 5 for v in a}) == 5, a)
    for t, d, h, words in [(5, 0, 2, ()), (5, 1, 2, ()), (5, 2, 2, (A,)),
                           (6, 0, 2, ()), (6, 1, 2, ()), (6, 2, 2, ()),
                           (6, 3, 2, (B,)), (6, 4, 3, (C, E))]:
        hits = [(a, v) for a, v in block(t, d) if v >= h]
        want = [(b, apex(b)) for a in words for b in (a, reflect(a))]
        require(sorted(hits) == sorted(want), (t, d, hits, want))
    require([apex(a) for a in (A, B, C, E)] == [3, 2, 3, 4], "heights")
    print("Hole thresholds and five actual prime blocks passed")
    g = [v//2 for v in fold(A)]
    require((edge(g[:-1][::-1]), edge(g[1:])) == (8, 6), g)
    extensions = {}
    for x in list(range(-18, 0, 2)) + list(range(26, 39, 2)):
        b = (x,) + A if x < 0 else A + (x,)
        pay = apex(b[:-1] if x < 0 else b[1:])
        if possible(b) and pay <= 1:
            extensions[x] = pay
            require(apex(b) == 3-pay, b)
    require(extensions == {-16: 0, -18: 1, 38: 1}, extensions)
    for x, p in [(-16, 18540463), (-18, 57721211), (38, 5436269)]:
        b = (x,) + A if x < 0 else A + (x,)
        examples(normalize(b), p)
    print("Three actual same-winner extensions", extensions)


if __name__ == "__main__":
    main()
