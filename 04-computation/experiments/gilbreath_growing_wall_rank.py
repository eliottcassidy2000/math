"""Reproduce the finite controls for the growing entrance countermodel."""
from itertools import product
from math import comb


def check(test):
    if not test:
        raise ArithmeticError("growing wall control failed")


def advance(h, y=1, minus=()):
    v = [y]
    for i, a in enumerate(h, 1):
        v.append(a-v[-1] if i in minus else a+v[-1])
    return tuple(v[1:])


def state(h, recent):
    return tuple(x % 3 for x in h[:4]), recent


def viable():
    choices = (0, 2, 3, 4, 5)
    states = {(h, (a, b)) for h in product(range(3), repeat=4)
              for a, b in product(choices, repeat=2) if not a or a != b}
    edges = {}
    for x in states:
        h, recent = x
        base = advance(h+(0,))[-1]
        edges[x] = []
        for j in choices:
            if j and j in recent:
                continue
            v = advance(h+(0,), minus=(j,))
            label = (v[-1]-base) % 3
            if label or not j:
                edges[x].append((state(v, (recent[1], j)), label, j))
    while True:
        keep = {x for x in states
                if len({d for z, d, _ in edges[x] if z in states}) >= 2}
        if keep == states:
            break
        states = keep
    check(len(states) == 1281)
    allowed = {x: [j for z, _, j in edges[x] if z in states] for x in states}
    for x in states:
        h, _ = x
        for y in (1, 4):
            for last in range(3):
                v = h+(last,)
                opts = {advance(v, y, (i,))[-1] % 3 for i in allowed[x]}
                check(len(opts) >= 2)
                for c in range(3):
                    possible = opts | {(-a) % 3 for a in opts} | {(-2*c-a) % 3 for a in opts}
                    if len(possible) < 3:
                        check(opts == {1, 2} and c == 0)
    return allowed


def seed(allowed):
    h = (4,)*6+(2,)
    q = 2
    hist = []
    for t in range(1, 19):
        h = advance(h, 1, ({3: 2, 5: 3, 6: 2}.get(t, 0),))
        q = (q+2*h[-1]) % 3
        check(q and min(h) > 0)
        hist.append((tuple(a % 3 for a in h), q))
        if t >= 9:
            check(state(h, (0, 0)) in allowed)
    check(hist[8] == hist[17])
    print("states, seed residues", len(allowed), [v for _, v in hist])


def fold(x):
    return [abs(u-v) for u, v in zip(x, x[1:])]


def sources():
    # For every word with w_0=1, trace every live site for the stated time.
    count = 0
    for b in range(1, 11):
        period = 1 << b.bit_length()
        for tail in product((0, 1), repeat=b):
            labels = [0] + [i+1 if bit else None for i, bit in enumerate(tail)]
            for _ in range(sum(tail)*period):
                labels = [None if (a is None) == (v is None)
                          else a if a is not None else v
                          for a, v in zip([None]+labels, labels)]
            check(all(a in (None, 0) for a in labels))
            count += 1
    print("ancestry words", count)


def triangle(allowed, b, internal):
    # Full finite examples use the small reference register u=8.
    # They check positivity directly, independently of the asymptotic choice of T.
    u = 8
    a = 8*b*(1 << (len(internal)+2).bit_length())
    n = a+4*b+2
    marked = {a, a+4*b-4, a+4*b, n} | {a+4*j for j in internal}
    g = [1, 1, 2, 4]
    g += [6 if (i+1) % u else 5+2*((i//u) % 2) for i in range(a)]
    g += [6]*(u-1)+[2]
    h = (4,)*6+(2,)
    q = (3+2*sum(g)) % 3
    recent = (0, 0)
    for t in range(1, 4*b+3):
        y = 4 if a+t in marked else 1
        opts = [{3: 2, 5: 3, 6: 2}.get(t, 0)] if t <= 9 else allowed[state(h, recent)]
        for di, ext in product(opts, (6, 7, 0) if b == 32 and t in (40, 97) else (0,)):
            new = advance(h, y, (di, ext))
            if min(new) > 0 and (q+2*new[-1]) % 3:
                break
        else:
            raise ArithmeticError("failed finite extension")
        h = new
        q = (q+2*h[-1]) % 3
        recent = recent[1], di
        g.append(h[-1])
    q = 3
    for x in g:
        q += x*2
        check(x > 0 and q % 3)
    s = u-1+n
    N = s+4
    check(len(g) == N+1)
    if b == 32:
        for prime in (2, 3):
            test = g
            for t in range(9):
                windows = [4+a+4*l-10-v for v, l in enumerate(internal)]
                x, z = [test[i:i+30] for i in windows]
                for c, d in product(range(prime), repeat=2):
                    if c or d:
                        check(len({(c*w+d*r) % prime for w,r in zip(x,z)}) > 1)
                test = fold(test) if prime == 2 else [r-w for w,r in zip(test, test[1:])]
        print("binary and ternary rank controls, dates 0 through 8")
    row = g
    origins = list(range(N+1))
    for t in range(N):
        check(row[0] <= 1)
        if t == u-1:
            check(row[:4] == [0, 1, 2, 2])
            check(row[4:] == [1+3*(j in marked) for j in range(n+1)])
        if t == s:
            check(row == [1, 1, 1, 1, 3])
        origins = [origins[i+(v>w)] for i, (w,v) in enumerate(zip(row,row[1:]))]
        row = fold(row)
    check(row == [2] and origins == [4+a+u-2])
    print("full triangle", N, "source at", origins[0])


def aligned():
    check(all(comb(7, i) % 2 for i in range(8)))
    for w in ((1, 0, 1, 1), (0, 0, 1, 1)):
        for z in (0, 3):
            v = list(w)
            for _ in range(4):
                v = fold(v+[z])
                check(v[0] in (0, 1))
            check(v == [w[0] ^ (z > 0), 0, 1, 1])


if __name__ == '__main__':
    choices = viable()
    seed(choices)
    sources()
    aligned()
    triangle(choices, 8, (3,))
    triangle(choices, 16, (4, 9))
    triangle(choices, 32, (10, 24))
