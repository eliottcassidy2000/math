"""Integer and parity checks for the nested intervals and odd first-failure proofs."""
from collections import Counter
from itertools import product
from math import comb, isqrt


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def triangle(word):
    rows = [word]
    while len(rows[-1]) > 1:
        x = rows[-1]
        rows.append(tuple(abs(a - b) for a, b in zip(x, x[1:])))
    return rows


def greedy(rows):
    """Return (height, left, right) at each depth, starting at the input."""
    i = 0
    points = []
    for d in range(len(rows)-1, -1, -1):
        h = rows[d][i]
        points.append((h, i, i+d))
        if d:
            a, b = rows[d-1][i:i+2]
            check(abs(a-b) == h and a != b, rows, d)
            i += b > a
    return points[::-1]


def schedule(points):
    return tuple(item for d, item in enumerate(points)
                 if d+1 == len(points) or points[d+1][0] != item[0])


def unique_lift(coarse, layers):
    # Reconstruct the high-pair lift from the marked intervals alone.
    # The previous interval sits strictly inside the new one in cardinality.
    out = [None] * len(coarse)
    last = None
    for h, a, b in layers:
        if last is None:
            choices = [(i, i, i) for i in range(a, b+1)]
        else:
            u, v = last
            step = v - u + 1
            choices = [(i, i, i+step) for i in range(u-1, a-1, -1)]
            choices += [(i, i-step, i) for i in range(v+1, b+1)]
        for i, lo, hi in choices:
            ok = []
            for bit in (0, 1):
                out[i] = 2*coarse[i] + bit
                if triangle(out[lo:hi+1])[-1][0] % h == 0:
                    ok.append(out[i])
            check(len(ok) == 1, layers, choices)
            out[i] = ok[0]
        last = a, b
    return tuple(out)


def inspect():
    all_words = bad = odd = even = rising = 0
    controls = []
    for n in range(1, 8):
        collisions = set()
        for x in product(range(7), repeat=n):
            all_words += 1
            rows = triangle(x)
            h = rows[-1][0]
            if h < 2:
                continue
            bad += 1
            route = greedy(rows)
            layers = schedule(route)
            size = 0
            for v, a, b in layers:
                check(all(y % v == 0 for y in rows[size][a:b+1-size]), x, layers)
                size = b - a + 1
            coarse = tuple(a//2 for a in x)
            key = coarse, layers
            check(key not in collisions and unique_lift(coarse, layers) == x, x)
            collisions.add(key)
            if x[0] != 1 or max(row[0] for row in rows[:-1]) > 1:
                continue
            N = n-1
            s = max(d for d in range(N) if rows[d][0] == 1)
            check(rows[s] == (1,)*(N-s)+(h+1,), x)
            u = next(d for d, v in enumerate(route) if v[0] == h+1)
            edge = tuple(row[-2] & 1 for row in rows[:-1])
            if h % 2:
                odd += 1
                check([d for d in range(u, N) if edge[d]] == [s], x, edge)
                for i in range(N):
                    j = N-1-i
                    low = sum(edge[d] for d in range(u) if d & j == d)
                    check(x[i] % 2 == (low + int(s & j == s)) % 2, x, i)
                if all(x) and u > 1 and len(layers) == 4:
                    rising += 1
                    left = route[u-1][1]
                    check(all(z % route[1][0] == 0
                              for z in rows[1][left:left+u-1]), x)
            else:
                even += 1
                if not controls and any(edge[u:s]):
                    controls.append((x, u, s, edge))
    check(controls and rising, controls, rising)
    print('words, bad, odd/even first failures from 1, three positive payments with u>1:',
          all_words, bad, odd, even, rising)
    print('even exception to the one-mark inference:', controls[0])


def counts():
    # Extend an inner interval at either end by a combined positive length.
    checked = 0
    for n in range(1, 24):
        prev = [0] + [1] * n
        coeff = [1]
        for k in range(2, n+1):
            prev = [sum((z+1)*prev[t-z] for z in range(1, t)) for t in range(n+1)]
            coeff.append(prev[n])
        for cap in range(2, 22):
            via_growth = sum(comb(cap-1, i+1) * c for i, c in enumerate(coeff))
            closed = sum(comb(n+2*j-1, 2*j) for j in range(cap-1))
            check(via_growth == closed, n, cap)
            checked += 1
    print('interval counts:', checked)


def prime_edges():
    limit = 200000
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    qs = [i for i in range(3, limit+1) if sieve[i]]
    # A separate direct Lucas check for selected endpoint and depth pairs.
    w = 0
    hist = Counter()
    for N, (a, b) in enumerate(zip(qs, qs[1:]), 1):
        w = (w << 1) | (((b-a)//2) & 1)
        shift = 1
        while shift <= N:
            w ^= w << shift
            shift <<= 1
        w &= (1 << N)-1
        if N < 128:
            row = tuple((qs[i+1]-qs[i])//2 for i in range(N))
            expected = sum((r[-1] & 1) << i for i, r in enumerate(triangle(row)))
            check(w == expected, N)
            continue
        top = w.bit_length()-1
        second = (w & ~(1 << top)).bit_length()-1 if w else -1
        hist[N.bit_length()-1, second < N//4] += 1
        if N % 97 == 0:
            for d in (N//4, N-1, second, top):
                if d < 0:
                    continue
                value = sum((qs[N-i]-qs[N-1-i])//2 for i in range(d+1) if i & d == i)
                check((value & 1) == ((w >> d) & 1), N, d)
    print('actual prime prefixes from 128, second mark below N//4:',
          sum(hist.values()), sum(v for (k, low), v in hist.items() if low))


if __name__ == '__main__':
    counts()
    inspect()
    prime_edges()
