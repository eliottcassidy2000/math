"""Consecutive-prime witnesses and a small translated Newton identity test."""
from math import isqrt


def primes(lo, hi):
    return [n for n in range(lo, hi+1, 2)
            if all(n % d for d in range(3, isqrt(n)+1, 2))]


def diff(g):
    return [abs(b-a) for a, b in zip(g, g[1:])]


def witness(p, g, height):
    ps = primes(p, p+2*sum(g))
    assert [(y-x)//2 for x, y in zip(ps, ps[1:])] == g
    rows = [g]
    while len(rows[-1]) > 1:
        rows.append(diff(rows[-1]))
    assert rows[-1] == [height]
    j = 0
    directions, toll = [], []
    for w in rows[-2::-1]:
        a, b = w[j:j+2]
        assert a != b
        directions.append(int(a > b))
        toll.append(min(a, b))
        j += int(b > a)
    assert g[j] == height+4
    r = pow(ps[j+1]*pow(ps[j], -1, 32), 4, 32)
    assert r == (17 if height == 2 else 1)
    if len(g) == 10:
        assert j == 4
        assert directions[::-1] == [1,1,1,0,0,1,1,0,0]
        assert toll[::-1] == [1,1,0,0,1,0,0,0,1]
        assert rows[-2] == [1, height+1]
        assert rows[7][2] == height+1
    else:
        assert g.count(max(g)) == 1 and g[j] == max(g)
    signs = [[(b>a)-(a>b) for a,b in zip(w,w[1:])] for w in rows[4:]]
    print(p, g[j], height, toll[::-1], r)
    return [x % 4 for x in ps], directions, toll, sum(g), signs if len(g)==10 else None


def branches():
    p = 164899223
    ps = primes(p-3000, p+3000)
    i = ps.index(p)
    g = [(b-a)//2 for a,b in zip(ps, ps[1:])]
    for _ in range(3):
        g = diff(g)
    assert g[i] == 21
    active = {i}
    for t in range(4, 21):
        assert all(0 < a < len(g)-1 for a in active)
        active = {j for a in active for j in (a-1,a) if g[a]-g[2*j+1-a] >= 2}
        g = diff(g)
        if t == 19:
            assert [g[a] for a in active] == [2]
    assert not active


def P(j, x):
    return int(j >= 0 and j & ~x == 0)


def pulses():
    for B in (2,4,8):
        for k in range(1, 10):
            ell = k//B
            for D in range(k+1, 18):
                d, w = divmod(D, B)
                for c in range(1, 13):
                    C, z = divmod(c, B)
                    coeff = {}
                    for x in range(-c, 2*B+17):
                        Y, y = divmod(x, B)
                        r = sum(P(D-j,c)*P(j,x) for j in range(k+1,D+1)) % 2
                        v = (x+c)//B-C
                        K = sum(P(d-h,C)*P(h,v) for h in range(ell+1,d+1)) % 2
                        e = r ^ (K * P(w, y+z))
                        if P(ell,Y):
                            assert coeff.setdefault(y, e) == e
                        else:
                            assert e == 0
    print("translated pulse tests passed")


if __name__ == "__main__":
    assert witness(416284391,[9,16,9,5,6,1,2,1,2,7],2) == witness(
        634686743,[3,4,3,9,8,1,2,3,16,9],4)
    assert witness(823703,[3,4,2,1,2,1,6,3],2) == witness(
        1143047,[1,2,4,3,2,1,8,1],4)
    branches()
    pulses()
