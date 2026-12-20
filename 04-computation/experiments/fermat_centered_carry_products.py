"""Exact orbit controls for centered odd products and the J-pair correction."""
from math import gcd


def check(ok):
    if not ok:
        raise AssertionError("failed carry identity")


def mask(bits):
    return sum(1 << i for i, value in enumerate(bits) if value)


def parity(x):
    return x.bit_count() & 1


def move(f, perm):
    return mask((f >> i) & 1 for i in perm)


def windows():
    # At F_3 all odd 16-bit cyclic words occur with a flipping height.
    # Test every ordered pair of intervals in 0,...,3.
    spans = [(i, j) for i in range(4) for j in range(i, 4)]
    flags = [[0]*len(spans) for _ in spans]
    for word in range(1 << 16):
        if not parity(word):
            continue
        pref = [0]
        for i in range(4):
            shift = ((word << 16 | word) >> i) & 65535
            pref.append(pref[-1] ^ shift)
        v = [pref[j+1] ^ pref[i] for i, j in spans]
        for i, a in enumerate(v):
            for j, b in enumerate(v):
                flags[i][j] |= 1 << parity(a & b)
    counts = [0]*4
    for i, (a, b) in enumerate(spans):
        for j, (c, d) in enumerate(spans):
            target = 3 if a+b != c+d else (1 << ((b-a+1) & 1))
            check(flags[i][j] == target)
            counts[target] += 1
    print("F3 interval pairs, constant 0, constant 1, variable", *counts[1:])


def test(m, n=None):
    # Full square counts. Auxiliary moduli use arbitrary flipping heights.
    roots = [0]*m
    for x in range(m):
        roots[x*x % m] += 1
    h = bytearray(m)
    orbit = [-1]*m
    reps = []
    for j in range(1, m):
        if orbit[j] != -1:
            continue
        x, i = j, 0
        while orbit[x] == -1:
            orbit[x] = len(reps)
            h[x] = (i if n is None else (x-1).bit_count()) & 1
            x, i = 2*x % m, i+1
        check(x == j and i % 2 == 0)
        reps.append(j)
    check(all(h[x] != h[2*x % m] for x in range(1, m)))
    if n is None:
        z = next(t for t in range(1, m) if pow(t, 4, m) == 2)
        a = z*z % m
    else:
        k = 1 << n
        check(m == 2**k + 1)
        a = 1 + 2**(k//2)
        check(a*a % m == pow(2, 1+k//2, m))
    check(roots[a] > 0)
    labels = [x for x in (1, 2, 3, 5, 7, 11, 13, 37, 19, 23, 27, 29, 31,
                          41, 47, 71, 107, 161, a) if gcd(x, m) == 1]
    check(len(set(labels)) == 19)
    strata = set()
    for s in labels:
        inv = pow(s, -1, m)
        masks = {}
        for i, x in enumerate(reps):
            for deg in (roots[x]+roots[inv*x % m], 2*roots[x]):
                if deg:
                    masks[deg] = masks.get(deg, 0) ^ (1 << i)
        strata.update(v for v in masks.values() if v)
    whole = (1 << len(reps))-1
    strata.add(whole)

    def perm(t):
        return [orbit[x*t % m] for x in reps]

    def D(v, height=h):
        return mask(height[x] ^ height[v*x % m] for x in reps)

    da, pa = D(a), perm(a)
    check(move(da, pa) == da ^ whole)
    for w in strata:
        check(w == move(w, pa))

    def split(db, w):
        flips = db ^ move(db, pa)
        changes = (w & flips & (whole ^ da)).bit_count()
        check(changes % 2 == 0)
        return parity(w & da & db), (changes >> 1) & 1

    for t in labels:
        pt = perm(t)
        d2, d4 = D(t*t), D(t**4)
        check(all(move(move(w, pt), pt) == w for w in strata))

        def read(i, j):
            c, d = pow(t, i, m), pow(t, j+1, m)
            return mask(h[x*c % m] ^ h[x*d % m] for x in reps)

        for i, j, keep in [(0, 1, 1), (1, 2, 1), (2, 4, 1), (1, 3, 0)]:
            r = read(-i, i+1-keep) & read(-j, j+1-keep)
            both = r ^ move(r, pt)
            for w in strata:
                check(parity(w & both) == keep*parity(w & d2))
        for w in strata:
            local, carry = split(d4, w)
            check(local ^ carry == parity(w & d2))
    print("ring, orbits, labels, distinct masks incl. full",
          m, len(reps), len(labels), len(strata))
    if n is None:
        return
    sq = mask(roots[x] > 0 for x in reps)
    print("actual square class, t=3, local and carry", *split(D(81), sq))
    # Copy a height from each first fourth-power coset to its 9-translate.
    paired = bytearray(m)
    seed = set()
    for z in range(1, m):
        seed.add(pow(z, 4, m))
        seed.add(3*pow(z, 4, m) % m)
    check(len(seed)*2 == m-1 and all(9*x % m not in seed for x in seed))
    for x in seed:
        paired[x] = paired[9*x % m] = h[x]
    check(all(paired[x] != paired[2*x % m] for x in range(1, m)))
    for v in (a, 81, 81**2):
        check(all((paired[x] ^ paired[v*x % m]) ==
                  (paired[9*x % m] ^ paired[9*v*x % m]) for x in seed))
    da = D(a, paired)
    check(split(D(81, paired), sq) == (0, 1))
    check(parity(sq & D(9, paired)) == 1)


if __name__ == "__main__":
    windows()
    test(257, 3)
    test(65537, 4)
    test(113**2)
    test(113*257)
    test(113*577)
