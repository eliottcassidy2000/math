"""Actual integer walls, strip decoding and independent signed and folded rows."""
from itertools import accumulate, product
from math import gcd

PREFIX = (1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 10, 9, 8, 7, 6)
MARK = (2, 6, 7, 8, 7, 8, 9, 10, 11, 10, 11, 10, 11, 12, 13, 14,
        13, 12, 11, 12, 13, 12, 11, 10, 11, 10, 11, 10, 9, 8, 7, 6)
PLAIN = (5, 4, 3, 2, 1, 2, 3, 4, 5, 6, 7, 8, 7, 6, 5, 4,
         5, 6, 7, 8, 9, 10, 11, 10, 11, 10, 11, 10, 9, 8, 7, 6)
ENDING = (2, 3)


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def diff(a):
    return tuple(y-x for x, y in zip(a, a[1:]))


def fold(a):
    return tuple(map(abs, diff(a)))


def make(bits, pair=(PLAIN, MARK)):
    return PREFIX+tuple(x for bit in bits for x in pair[bit])+ENDING


def decode(g, start, wheel):
    p = tuple(accumulate((start,)+tuple(2*x for x in g)))
    check(all(gcd(x, wheel) == 1 for x in p))
    k = tuple((x+1)//6 for x in p[2:])
    z = tuple((x+1) % 6 // 2 for x in p[2:])
    d = diff(k)
    words = list(product((0, 1), repeat=2))
    for j in range(7):
        words = [w+(t,) for w in words for t in (0, 1)
                 if abs(3*d[j]+w[-1]-w[-2]-(3*d[j+1]+t-w[-1])) % 3 == 1]
    check(words == [z[:9]] and z[:9] == (0, 1, 0, 0, 1, 0, 0, 1, 0))
    for j in range(7, len(d)-1):
        choices = [t for t in (0, 1)
                   if abs(3*d[j]+z[j+1]-z[j]-(3*d[j+1]+t-z[j+1])) % 3 == 1]
        check(choices == [z[j+2]])


def triangle(g):
    rows = [g]
    while len(rows[-1]) > 1:
        rows.append(fold(rows[-1]))
    check(all(r[0] <= 1 for r in rows[:-1]))
    check(rows[-3:] == [(1, 1, 3), (0, 2), (2,)])
    check(all(x % 3 == 1 for x in rows[1][2:]))
    path = []
    j = 0
    for r in reversed(rows):
        if j+1 < len(r) and r[j+1] > r[j]:
            j += 1
        path.append(r[j])
    check(path == [2, 2]+[3]*(len(rows)-4)+[4, 6])


def loops():
    for loop, marking in ((MARK, True), (PLAIN, False)):
        check(len(loop) == 32 and sum(loop) % 105 == 0 and loop[-1] == 6)
        check(fold((6,)+loop) == ((4, 4) if marking else (1, 1))+(1,)*30)
        check(all(gcd(x, 105) == 1 for x in accumulate((59,)+loop)))
    count = 0
    for M in (1, 2, 4, 8):
        for tail in product((0, 1), repeat=M-1):
            g = make((1,)+tail)
            decode(g, 17, 210)
            triangle(g)
            count += 1
    print('complete 210 triangles', count)


def wheel11():
    Q, start = 1155, (6, 269)

    def path(mark):
        states = {(6, 277): (2, 6)} if mark else {start: ()}
        for _ in range(int(mark), 128):
            nxt = {}
            for (x, a), prefix in states.items():
                for first, second in product((-1, 1), repeat=2):
                    y, t = x+first, x+first+second
                    if not (1 <= y <= 19 and 1 <= t <= 19):
                        continue
                    if gcd(a+y, Q) == gcd(a+y+t, Q) == 1:
                        nxt.setdefault((t, (a+y+t) % Q), prefix+(y, t))
            states = nxt
        check(start in states)
        return states[start]

    pair = path(False), path(True)
    for bit, v in enumerate(pair):
        check(len(v) == 256 and v[-1] == 6 and sum(v) % Q == 0)
        check(fold((6,)+v) == ((4, 4) if bit else (1, 1))+(1,)*254)
        check(all(gcd(a, Q) == 1 for a in accumulate((269,)+v)))
    for bits in [(1,), (1, 0), (1, 1)]:
        g = make(bits, pair)
        decode(g, 1487, 2310)
        triangle(g)
    print('2310 loop sums', *(sum(v) for v in pair))
    return pair


def rank(rows, p):
    pivots = {}
    for word in rows:
        a = [x % p for x in word]
        while any(a):
            k = next(i for i, v in enumerate(a) if v)
            if k not in pivots:
                pivots[k] = [v*pow(a[k], -1, p) % p for v in a]
                break
            a = [(v-a[k]*w) % p for v, w in zip(a, pivots[k])]
    return len(pivots)


def ranks(pair):
    # Directly evolve each disjoint cone, without storing the full long triangle.
    C, m, K, D = len(pair[0]), 256, 3, 2
    if C == 256:
        m = 1024
    M = 64*m//C
    marks = [0]+[10*m*v//C for v in range(1, K+1)]
    bits = [int(i in marks) for i in range(M)]
    g = make(bits, pair)
    x = [14+C*i-3*m-C*v for v, i in enumerate(marks[1:])]
    check(all(j-i > 8*m for i, j in zip(x, x[1:])) and min(x) > 14)
    check(max(x)+8*m < len(g)-2)
    cones = [g[i:i+8*m] for i in x]
    signed = cones

    def windows(words):
        return [a[d:d+6*m] for a in words for d in range(D)]

    for t in range(m):
        if t < 4 or t in (m//2, m-1):
            A, B = windows(cones), windows(signed)
            ones = [(1,)*(6*m)]
            for p in (2, 3, 5):
                check(rank(ones+B, p) == K*D+1, 'signed', p, t)
                check(rank(ones+A, p) == (1 if p == 3 and t else K*D+1), 'folded', p, t)
            if t:
                check(rank(ones+[tuple(a-b for a, b in zip(r, s))
                                 for r, s in zip(A, B)], 3) == K*D+1)
        cones = [fold(a) for a in cones]
        signed = [tuple(t % 30 for t in diff(a)) for a in signed]
    print('rank checks', C, m, K, D)


if __name__ == '__main__':
    loops()
    pair = wheel11()
    ranks((PLAIN, MARK))
    ranks(pair)
