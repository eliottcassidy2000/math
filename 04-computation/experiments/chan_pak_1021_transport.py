"""Binary arms of marked arcs and the 23 -> 25 ladder."""
from itertools import permutations, product
from math import gcd, isqrt

from chan_pak_last_win import P
from chan_pak_splice_direct_dp import board, paths
from chan_pak_two_apex_23_61 import transfer


def profile(rows, mask):
    h = K = L = R = alpha = beta = height = 0
    for w in permutations(range(len(rows))):
        def valid(a):
            return all(rows[i] >> j & 1 for i, j in zip(a, a[1:]))
        if valid(w):
            h += 1
            alpha += (mask >> w[0]) & 1
            beta += 1 - ((mask >> w[-1]) & 1)
        for k in range(len(w)+1):
            p, q = w[:k], w[k:]
            if valid(p) and valid(q):
                K += 1
                left = not p or not (mask >> p[-1] & 1)
                right = not q or (mask >> q[0] & 1)
                L += bool(p) and left
                R += bool(q) and right
                height += left and right
    return h, K, L, R, alpha, beta, height


def arms(profile, x, y):
    h, K, L, R, a, b, c = profile
    return c + (L+h)*x + (R+h)*y + K*x*y - h*(P(x)+P(y)) - a*(x&1) - b*(y&1)


def bits(x):
    return tuple(map(int, bin(x)[2:])) if x else ()


def direct(rows, mask, x, y):
    m = len(bits(x))
    flags = bits(x) + tuple((mask >> j) & 1 for j in range(len(rows))) + tuple(
        1-j for j in bits(y)[::-1])
    n = len(flags)
    adj = [(1 << n)-(2 << i) for i in range(n)]
    for i, r in enumerate(rows):
        adj[m+i] = (r << m) | ((1 << n)-(1 << (m+len(rows))))
    for i, flag in enumerate(flags):
        if not flag:
            adj[i] |= 1 << n
    adj.append(sum(flag << i for i, flag in enumerate(flags)))
    return paths(adj)


def ladder(y):
    return 23 + 96*y*(y+1) - 6*P(y) - 2*(y&1)


def main():
    for n in range(1, 4):
        for rev in product(range(2), repeat=n*(n-1)//2):
            seq = iter(rev)
            rows = [0]*n
            for i in range(n):
                for j in range(i+1, n):
                    u, v = (i,j) if next(seq) else (j,i)
                    rows[u] |= 1 << v
            for mask in range(1 << n):
                p = profile(rows, mask)
                for x, y in product(range(4), repeat=2):
                    assert direct(rows, mask, x, y) == arms(p, x, y)
                for i in range(n):
                    if mask >> i & 1:
                        continue
                    q = profile(rows, mask | (1 << i))
                    E, S = p[2]-q[2], q[3]-p[3]
                    d = gcd(E,S)
                    x, y = 2*S//d, 2*E//d
                    assert arms(q,x,y)-arms(p,x,y) == q[-1]-p[-1]
    for j, core in enumerate(((1,0,2,1), (1,1,2,1))):
        adj = board(core, ())
        p = profile([v & 31 for v in adj[:-1]], adj[-1])
        print(core, p)
        assert p == (3,48,30-6*j,27+12*j,3,2,23+2*j)
        for x, y in product(range(32), repeat=2):
            w = bits(x)+core+tuple(3-z for z in bits(y)[::-1])
            assert transfer(w)[0] == arms(p,x,y)
            if x == 2*y:
                assert arms(p,x,y) == ladder(y)+2*j
    for y in range(10000):
        F = 45*y*(3*y+1)//2-1
        assert 15*(ladder(2*y)-ladder(y)-2*(y&1)) == 64*(F+1)
    for y in (2,14,18,56):
        a = ladder(y)
        print(y,a,a+2)
        for n in (a, a+2):
            assert all(n % d for d in range(2,isqrt(n)+1))


if __name__ == "__main__":
    main()
