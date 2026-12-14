"""Checks for GILBREATH-WALL-RESCUE.md. Run python3 gilbreath_wall_rescue.py."""
from itertools import product
from math import comb, isqrt


def rows_of(gaps):
    a = [list(gaps)]
    while len(a[-1]) > 1:
        a.append([abs(u-v) for u, v in zip(a[-1], a[-1][1:])])
    return a


def diff_rank(rows):
    pivots = {}
    for x, y in zip(rows, rows[1:]):
        z = x ^ y
        while z:
            j = z.bit_length()
            if j not in pivots:
                pivots[j] = z
                break
            z ^= pivots[j]
    return len(pivots)


def panel(f, B, stitched):
    n = len(f)-1
    A, s = divmod(n, B)
    rows = []
    for u in range(A):
        row = 0
        for v in range(B):
            i = B*(u+(v <= s))+v if stitched else 1+B*u+v
            assert 1 <= i <= n
            row |= f[i] << v
        rows.append(row)
    return diff_rank(rows)


def inspect(gaps):
    a = rows_of(gaps)
    n = len(gaps)-1
    w = [row[0] for row in a]
    b = [a[n-1-j][j] for j in range(n)]
    f = [0]
    for g in gaps[:-1]:
        f.append(f[-1] ^ (g & 1))
    for j, z in enumerate(b):
        assert z % 2 == sum(comb(j, k)*w[n-1-k] for k in range(j+1)) % 2
    for i, label in enumerate(f):
        assert label == (f[-1]+sum(b[j]*comb(n-i, n-j) for j in range(n))) % 2
    p = [0]
    for z in b:
        p.append(p[-1]+(z & 1))
    for B in (1, 2, 4):
        for stitched in (False, True):
            R = panel(f, B, stitched)
            for m in range(n+1):
                assert R <= (n-m)//B + (2-stitched)*p[m]

    straight = gaps[n]-sum(b)
    candidates = [b[0]-a[n-1][1], straight]
    parity_test = straight <= 1
    for x in range(1, n):
        t = n-1-x
        L, M, R = a[t][x-1:x+2]
        D = min(L, 2*M-L)-R
        candidates.append(D-sum(b[:x-1]))
        if x >= 2 and min(L, M)-R > 1+p[x-1]:
            parity_test = False
    assert max(candidates) == w[n]
    failure = w[n] >= 2 and max(w[:-1]) <= 1
    if failure:
        assert not parity_test
        if w[0]:
            last_one = max(t for t, z in enumerate(w[:-1]) if z)
            u = n-last_one
            assert a[last_one] == [1]*u+[w[n]+1]
        for x in range(1, n):
            if candidates[1+x] == w[n]:
                t = n-1-x
                L, M, R = a[t][x-1:x+2]
                assert x >= 2
                assert min(L, M) >= w[n]+R+sum(b[:x-1])
                assert L <= 2**(x-1)
                if x == 2:
                    assert a[t] == [1, 2, 3, 0]
    return failure, parity_test


def path_trials():
    """All delayed reads in one small binary universe, both orientations."""
    length = 9
    n = length-1
    count = 0
    for f in product(range(2), repeat=length):
        a = rows_of(f)
        rank = {B: panel(f[:-1], B, False) for B in (2, 4)}
        for path in product(range(2), repeat=n-1):
            l = 0
            prev = path[0]
            active = []
            for k, d in zip(range(n-1, 0, -1), path):
                if a[k][l+prev]:
                    active.append(k)
                l += 1-d
                prev = d
            for B, R in rank.items():
                for q in range(1, R+1):
                    assert 2*sum(k >= q*B for k in active) >= R-q+1
                assert sum(active) >= B*((R+1)**2//4)
            count += 1
    return count


def primes(limit):
    sieve = bytearray([1])*(limit+1)
    for k in range(2, isqrt(limit)+1):
        if sieve[k]:
            sieve[k*k::k] = bytes((limit-k*k)//k+1)
    return [i for i in range(3, limit+1) if sieve[i]]


def prime_rectangles():
    p = primes(4_000_000)
    print("B n M plain stitched last-x-plain last-x-stitched")
    for B in (64, 128, 256, 512):
        n = B**2
        assert len(p) >= n+2
        M = max((p[i+1]-p[i])//2 for i in range(n+1))
        f = [(v//2) & 1 for v in p[:n+1]]
        R, S = [panel(f, B, mode) for mode in (False, True)]
        print(B, n, M, R, S, min(n-1, n+1-B*(R-2*(M-2))),
              min(n-1, n+1-B*(S-M+2)))


def blocks(n, f, width, slack=0):
    """Dyadic mismatches that cannot reuse a later pulse."""
    marks = []
    for k in range(1, n.bit_length()-width):
        P = 1 << k
        B = P << width
        if P//2 <= n % B < P and slack <= P//8:
            if any(f[i] != f[i+P] for i in range(P, B//2-P+1)):
                marks.append(P)
    return marks


def pascal_transform(values):
    """Subset XOR transform, arbitrary positive length."""
    out = list(values)
    b = 1
    while b < len(out):
        for j in range(len(out)):
            if j & b:
                out[j] ^= out[j-b]
        b *= 2
    return out


def block_example():
    # One endpoint with four disjoint eligible digit blocks.
    n = (1 << 14)+sum(1 << (k-1) for k in (1, 4, 7, 12))
    p = primes(1_500_000)[:n+1]
    assert len(p) == n+1
    f = [(v//2) & 1 for v in p]
    marks = blocks(n, f, 2)
    assert marks == [2, 16, 128, 4096]
    c = pascal_transform(f[::-1])
    supports = []
    for P in marks:
        rows = []
        assert f[P] != f[2*P]
        for j in range(P, n+1):
            z, y = n-P, n-2*P
            if c[j] and ((j & z == j) != (j & y == j)):
                assert j & (3*P)
                rows.append(j)
        assert rows and not set(rows).intersection(supports)
        supports.extend(rows)
    print("endpoint", n, "marked P", marks)


if __name__ == "__main__":
    total = failures = 0
    for length in range(2, 8):
        for g in product(range(4), repeat=length):
            failure, _ = inspect(g)
            total += 1
            failures += failure
    print("tapes", total, "first failures", failures)
    witness = (1, 2, 4, 4, 1)
    assert inspect(witness) == (False, False)
    assert max(r[0] for r in rows_of(witness)) <= 1
    assert inspect((1, 2, 4, 1, 1))[0]
    for s in range(2, 15):
        g = (1,)+(2,)*s+(4,)+(3,)*6
        a = rows_of(g)
        assert a[s][1] == 2 and max(a[s+1]) <= 1
        assert all(inspect(g[:k]) == (False, True) for k in range(2, len(g)+1))
    print("binary word and path combinations", path_trials())
    prime_rectangles()
    block_example()
