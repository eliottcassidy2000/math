"""Two-sided mod-three decoding, Collatz parity lifts and genuine interior cores."""
from itertools import product
from math import isqrt


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def D(x):
    return tuple(abs(a-b) for a, b in zip(x, x[1:]))


def apex(row):
    while len(row) > 1:
        row = D(row)
    return row[0]


def T(n):
    return (3*n+1)//2 if n % 2 else n//2


def itinerary(n, u):
    w = []
    for _ in range(u):
        w.append(n % 2)
        n = T(n)
    return tuple(w), n


def gaps(steps, z):
    return tuple(3*k+b-a for k, a, b in zip(steps, z, z[1:]))


def edge(steps, z):
    """Predict last sign given earlier signs or return None for rejection."""
    a, b = (apex(gaps(steps, z+(v,))) for v in (0, 1))
    check(abs(b-a) == 1)
    v = (1-a)*(b-a) % 3
    return v if v < 2 and 3*steps[-1]+v-z[-1] > 0 else None


def transitions():
    total = accepted = 0
    for u in range(2, 6):
        codes = {itinerary(n, u)[0]: n for n in range(1 << u)}
        check(len(codes) == 1 << u)
        for steps in product(range(1, 4), repeat=u):
            seen = set()
            for z, n in codes.items():
                total += 1
                v = edge(steps, z)
                allowed = [b for b in (0, 1) if apex(gaps(steps, z+(b,))) % 3 == 1]
                check(allowed == ([] if v is None else [v]))
                if v is None:
                    continue
                accepted += 1
                y = z[1:]+(v,)
                check(y not in seen)
                check(edge(steps[::-1], tuple(1-t for t in y[::-1])) == 1-z[0])
                seen.add(y)
                _, after = itinerary(n, u)
                lift = n + ((v-after) % 2)*(1 << u)
                w, end = itinerary(lift, u)
                check(w == z and end % 2 == v and T(lift) % (1 << u) == codes[y])
    print("transitions, accepted:", total, accepted)


def recover(primes, u, j):
    """Decode using only the bins, u and the position of the 4."""
    bins = tuple((p+1)//6 for p in primes)
    steps = D(bins)
    options = []
    for first in (0, 1):
        z = (first,)
        for k in steps[j:j+u]:
            v = (2-3*k+z[-1]) % 4
            if v > 1:
                break
            z += (v,)
        if len(z) == u+1 and len(set(z)) > 1:
            options.append(z)
    check(len(options) == 1, bins)
    z = options[0]
    for i in range(j+u, len(steps)):
        v = edge(steps[i+1-u:i+1], z[-u:])
        check(v is not None)
        z += (v,)
    for i in range(j-1, -1, -1):
        v = edge(steps[i:i+u][::-1], tuple(1-t for t in z[:u][::-1]))
        check(v is not None)
        z = (1-v,)+z
    check(tuple(6*k-1+2*t for k, t in zip(bins, z)) == primes)
    # Independent location from the recovered label bits and Rule 90.
    rows = [tuple((k+t) % 2 for k, t in zip(bins, z))]
    while len(rows[-1]) > 1:
        rows.append(D(rows[-1]))
    i = 0
    for d in range(len(primes)-2, u, -1):
        i += rows[d][i+1]
    i += rows[u][i]
    check(i == j, primes, u, j)


def actual(limit=1000000):
    sieve = bytearray(b'\1')*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    primes = tuple(i for i in range(5, limit+1) if sieve[i])
    i = primes.index(9857)
    example = primes[i:i+8]
    check(example == (9857, 9859, 9871, 9883, 9887, 9901, 9907, 9923))
    a = tuple(x//2 for x in D(example))
    for expected in ((1,6,6,2,7,3,8), (5,0,4,5,4,5), (5,4,1,1,1),
                     (1,3,0,0), (2,3,0), (1,3), (2,)):
        check(a == expected)
        a = D(a)
    check(itinerary(3, 3) == ((1,1,0), 4) and itinerary(11, 3) == ((1,1,0), 13))
    recover(example[1:], 3, 0)
    row = tuple(d//2 for d in D(primes))
    path = [0]*len(row)
    depth = hits = interior = twins = 0
    best = (0, 0, 0)
    while max(row, default=0) >= 3:
        nxt = D(row)
        out = [0]*len(nxt)
        depth += 1
        for i, val in enumerate(nxt):
            k = i + (row[i+1] > row[i])
            if depth == 1 and row[k] == 6 and val == 4:
                out[i] = -1
            elif path[k] == -1:
                if val == 4:
                    out[i] = -1
                if val == 3:
                    out[i] = (depth, k)
            elif path[k] and val == 3:
                out[i] = path[k]
            if isinstance(out[i], tuple):
                u, j = out[i]
                word = primes[i:i+depth+2]
                recover(word, u, j-i)
                hits += 1
                interior += int(i < j < i+depth-u+1)
                twins += 2 in D(word)
                best = max(best, (depth, u, primes[i]))
        row, path = nxt, out
    check(hits and interior and twins)
    print("actual cones, internal cores, containing twins, deepest:", hits, interior, twins, best)


if __name__ == '__main__':
    transitions()
    actual()
