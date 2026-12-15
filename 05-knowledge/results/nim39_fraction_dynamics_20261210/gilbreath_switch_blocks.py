"""Spatial rank for a moving stage and the last stage with switches."""
from itertools import product
from random import Random

from gilbreath_switch_rank import lucas, read, rank


def newton(data):
    # Self-inverse lower Pascal transform. Works on a prefix of any length.
    z = list(data)
    for k in range((len(z)-1).bit_length()):
        j = 1 << k
        for i in range(j, len(z)):
            if i & j:
                z[i] ^= z[i-j]
    return z


def difference_rank(period, start, B):
    n = len(period)
    assert not n % B
    panel = [sum(period[(start+i+j) % n] << j for j in range(B))
             for i in range(0, n, B)]
    # A complete period including its wrap bounds every finite panel.
    return rank(x ^ y for x, y in zip(panel, panel[1:]+panel[:1]))


def last(f, q, B, delta):
    d = len(f)-q
    P = 1 << (max(len(f), B)-1).bit_length()
    period = newton(newton(f)+[0]*(P-len(f)))
    assert period[:len(f)] == list(f)
    known = [read(f, i, q) for i in range(d)]
    sites = {(i+delta)//B for i, w in enumerate(known) if w}
    components = sum(n-1 not in sites for n in sites)
    cost = (q-1)//B+len(sites)+components+3
    rho = difference_rank(period, -delta, B)
    assert rho <= cost

    # Explicitly compare the complete-block decomposition with the word.
    label = period[-delta:]+period[:-delta] if delta else period
    a = newton(label)
    w = newton(a[q:len(f)+delta]+[0]*max(0, len(f)+delta-P))
    assert w[delta:] == known
    Q, rem = divmod(d+delta, B)
    R, s = divmod(q, B)
    coeff = [0]*(Q*B)
    # Reconstruct all switch-derived coefficients up through the last full block.
    for n in sites | {0}:
        if n >= Q:
            continue
        line = newton(w[n*B:(n+1)*B])
        for t in range(n, Q):
            if lucas(t, n):
                for j in range(B):
                    coeff[t*B+j] ^= line[j]
    assert coeff == (a+[0]*delta)[q:q+Q*B]
    for u in range(P//B):
        for n in sites | {0}:
            if n >= Q:
                continue
            F = sum(lucas(t, n)*lucas(u, R+t) for t in range(Q)) % 2
            G = sum(lucas(t, n)*lucas(u, R+t+1) for t in range(Q)) % 2
            if n == 0:
                assert F ^ G == lucas(u, R) ^ lucas(u, R+Q)
            else:
                prev = sum(lucas(t, n-1)*lucas(u, R+t+1) for t in range(Q)) % 2
                assert prev ^ G == F ^ (lucas(Q, n)*lucas(u, R+Q))
    return len(sites), components, rho


def moving(f, q, c0, B):
    d = len(f)-q
    changes = {i for i in range(d) if read(f, i, q)}
    c, p = c0, 0
    large = []
    for j in reversed(range(d.bit_length())):
        D = 1 << j
        for right, size in [(True, d-c0), (False, c0)]:
            if not size & D:
                continue
            if D >= B:
                for k in range(D):
                    i = c+k if right else c-1-k
                    if read(f, i, q+p):
                        shift = D-1-c-k if right else k-c
                        large.append((q-1+p+D, shift))
            p += D
            c -= 0 if right else D
    blocks = {(m-c0)//B for m in changes}
    P = 1 << (max(len(f), B)-1).bit_length()
    word = [sum(lucas(i+a, k) for k, a in large) % 2 for i in range(P)]
    for r in range(B):
        assert difference_rank(word, c0+r, B) <= (2+(r != 0))*len(blocks)
    return len(large)


def experiment():
    tests = phases = terms = savings = 0
    for n in range(3, 9):
        for w in product((0, 1), repeat=n):
            for q in range(2, n):
                for B in (2, 4):
                    for delta in range(B):
                        count, clusters, _ = last(w, q, B, delta)
                        savings += count-clusters
                        tests += 1
                    for c in range(n-q+1):
                        phases += B
                        terms += moving(w, q, c, B)
    print("exhaustive final panels, moving phases, terms, adjacencies",
          tests, phases, terms, savings)
    rng = Random(134135807)
    for _ in range(500):
        B = 1 << rng.randrange(1, 6)
        q, d = rng.randrange(2, 40), rng.randrange(1, 155)
        base = [rng.randrange(2) for _ in range(q)]
        switches = [int(rng.randrange(9) == 0) for _ in range(d)]
        f = newton(base+newton(switches))
        last(f, q, B, rng.randrange(B))
        moving(f, q, rng.randrange(d+1), B)
    print("seeded stages", 500)
    B = 16384
    print("common-source thresholds", ((B-10)//2)*B-1, ((B-6)//2)*B-1)
    for T in [0, 16383, 10**6, 2**24, 84_000_000]:
        h = (T+1)//B
        print("T, sources", T, (B-h-3+h+6)//(h+7))


if __name__ == "__main__":
    experiment()
