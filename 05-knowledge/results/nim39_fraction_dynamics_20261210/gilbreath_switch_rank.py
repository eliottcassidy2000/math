"""Moving interval interpolation by changes and actual winner chains."""
from itertools import product
from random import Random
from math import gcd

from gilbreath_chain_rank import lucas, read
from gilbreath_positive_records import rows


def interpolate(f, base, r, left, right):
    lo, hi = base-left, base+right
    marks = {i for i in range(lo, hi) if read(f, i, r+2)}
    terms = [(k, -base) for k in range(r+2) if read(f, base, k)]
    added = []
    c, R = base, r
    for power in range(max(left, right).bit_length()-1, -1, -1):
        D = 1 << power
        for sign, length in [(1, right), (-1, left)]:
            if not length & D:
                continue
            assert (R-r) % D == 0
            for j in range(D):
                i = c+j if sign > 0 else c-1-j
                if read(f, i, R+2):
                    k = R+D+1
                    shift = D-1-c-j if sign > 0 else j-c
                    terms.append((k, shift))
                    added.append((D, k, shift))
            c -= D if sign < 0 else 0
            R += D
            assert all(sum(lucas(i+a, k) for k, a in terms) % 2 == f[i]
                       for i in range(c, c+R+2))
    for b in range(1, max(left, right).bit_length()+2):
        B = 1 << b
        phases = {(k % B, a % B) for D, k, a in added if D >= B}
        assert phases <= {((r+1) % B, (-i-1) % B) for i in marks}
        old = base-left//B*B
        t = r+(left//B+right//B)*B
        for D, k, a in added:
            if D < B:
                assert t+2 <= k <= t+1+2*(B-1)
                assert 0 <= old+a and old+a+t+1 < k
    return len(added)


def winner_chain(A, t, x):
    # Pick the actual larger parent at every ordinary step.
    H = A[t][x]
    assert H
    stages = []
    payments = 0
    while t:
        q, z, r = A[t][x], x, t
        while r:
            r -= 1
            a, b = A[r][z:z+2]
            assert a != b
            z += a < b
            payments += min(a, b)
            v = A[r][x:x+t-r+1]
            if min(v):
                break
        assert A[r][z] > q and gcd(*(y-v[0] for y in v)) == q
        assert all(y % q == 0 for i in range(r+1, t+1) for y in A[i][x:x+t-i+1])
        stages.append((r, t, x, z, q))
        t, x = r, z
    assert A[0][x] == H+payments
    return stages[::-1], payments


def switches(row):
    return [i for i, (a, b) in enumerate(zip(row, row[1:])) if (a ^ b) & 1]


def rank(seq):
    pivots = {}
    for x in seq:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def test_chain(word):
    A = rows(word)
    if A[-1][0] < 2:
        return 0, 0
    f = [0]
    for g in word:
        f.append(f[-1] ^ (g & 1))
    stages, loss = winner_chain(A, len(A)-1, 0)
    assert len(stages) <= loss
    odd = 0
    for r, t, x, z, q in stages:
        v = A[r][x:x+t-r+1]
        odd += q % 2
        assert bool(switches(v)) == bool(q % 2)
        for p in range(t-r):
            w = A[r+p+1][x:x+t-r-p]
            marks = set(switches(v))
            for i, y in enumerate(w):
                assert (y & 1) == sum(a >= i and (a-i) & ~p == 0 for a in marks) % 2
            if p == 0:
                assert all(min(v[a], v[a+1]) >= 1 for a in marks)
    assert odd <= (loss+1)//2
    for B in (2, 4, 8):
        panel = [sum(b << j for j, b in enumerate(f[i:i+B]))
                 for i in range(0, len(f)-B+1, B)]
        rho = rank(a ^ b for a, b in zip(panel, panel[1:]))
        simple = uniform = 0
        for r, t, x, z, q in stages:
            if not q & 1:
                continue
            costs = []
            for p in range(min(B, t-r+1)):
                w = A[r+p+1][x:x+t-r-p] if p < t-r else []
                costs.append(len({i % B for i, y in enumerate(w) if y & 1}))
            simple += 2*costs[0]+4
            uniform += 2*min(costs)+8
        assert rho <= simple and rho <= uniform
    return 1, odd


if __name__ == "__main__":
    n = count = 0
    for size in range(3, 10):
        for f in product((0, 1), repeat=size):
            for r in range(size-2):
                for b in range(size-r-1):
                    count += interpolate(f, b, r, b, size-r-2-b)
                    n += 1
    print("exhaustive interpolation cases, pulses", n, count, flush=True)
    rng = Random(2731)
    large = 0
    for _ in range(1000):
        l, h, r = rng.randrange(80), rng.randrange(80), rng.randrange(30)
        f = [rng.randrange(2) for i in range(l+h+r+8)]
        large += interpolate(f, l+3, r, l, h)
    print("seeded interpolation cases, pulses", 1000, large, flush=True)
    cases = targets = stages = 0
    for size in range(2, 8):
        for g in product(range(1, 6), repeat=size):
            a, b = test_chain(g)
            cases += 1
            targets += a
            stages += b
    print("positive tapes, hot apices, odd stages", cases, targets, stages)
    for a in [0, 50331648]:
        print("cutoff, rank, switches", a, rho := 16384-(a+1)//16384, (rho+5)//6)
