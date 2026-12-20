"""Direct power histories for the fixed square reads and their ternary selector."""
from itertools import product
from math import comb, prod


def require(ok):
    if not ok:
        raise ArithmeticError("depth control")


def v2(x):
    return (x & -x).bit_length() - 1


def trit(a, b):
    return -(b % 3) * ((a % 9) // 3) % 3


def one_case(factors):
    p = prod(q**e for q, e in factors)
    r = len(factors)
    d = [v2(q-1) for q, _ in factors]
    h = min(d)
    size = 1 << h
    depth = max(d) + 2
    require(h >= 3 and max(e for q, e in factors) <= size)
    starts = (1, 27, 27*pow(8, -1, p) % p)
    signs = {s: [int(pow(s, (q-1)//2, q) == 1) for q, _ in factors]
             for s in starts}

    # Direct iteration on positive half starts, with no factor data in the loop.
    words = list(range(1, (p+1)//2))
    ct = {s: [0] for s in starts}
    target = dict(zip(starts, starts))
    raw = [None]
    for j in range(1, depth+1):
        words = [x*x % p for x in words]
        for s in starts:
            t = target[s]
            ct[s].append(sum(1 for x in words if x and x*(x-t) % p == 0))
            target[s] = t*t % p
        raw.append(1 + 2*(words.count(0) + ct[1][j]))
        if j == 1:
            mixed = []
            for v in starts[1:]:
                t = v*v % p
                mixed.append(1 + 2*sum(x*(x-1)*(x-t) % p == 0 for x in words))
            require(mixed[0] == mixed[1])

    z = [q**(e//2) for q, e in factors]
    a, b = raw[1], mixed[0]
    require(a == prod(x+2 for x in z) and b == prod(x+4 for x in z))
    require(a*b % (3**r) == 0 and trit(a, b) == -b*comb(a, 3) % 3)
    require(trit(a, b) == int(r == 1))  # all cases have r >= 2 or are prime
    require(ct[27] == ct[starts[2]])
    for s in starts:
        F, signs_s = ct[s], signs[s]
        for j in range(1, depth+1):
            zeros = [q**(e - ((e-1)//(2**j) + 1)) for q, e in factors]
            gains = [int(j > t or yes) << min(j, t) for t, yes in zip(d, signs_s)]
            require(2*F[j] == prod(x+y for x, y in zip(zeros, gains))-prod(zeros))
            require((2*F[j]+1) % size == pow(1+(1<<j), sum(signs_s), size))
        neg_above = 0
        recovered = {}
        for j in range(depth-1, h-1, -1):
            diff = F[j+1]-F[j]
            block = 1 << (j-1)
            require(diff >= 0 and diff % block == 0)
            delta = diff//block % size
            count = sum((t > j and yes) or (t == j and not yes)
                        for t, yes in zip(d, signs_s))
            require(delta == count)
            require(((F[j+1] ^ F[j]) & block != 0) == bool(count % 2))
            above = sum(t > j for t in d)
            recovered[j] = delta - above + neg_above
            neg_above += recovered[j]
        require(all(recovered[j] == sum(t == j and not u for t, u in zip(d, signs_s))
                    for j in recovered))
    adjacent = 0
    for u in range(1, h+1, 2):
        for v in (u-1, u+1):
            if u % 3 and 1 <= v <= h and max(e for _, e in factors) <= 2**min(u,v):
                require(raw[u]*raw[v] % (3**r) == 0)
                require(bool(trit(raw[u], raw[v])) == (r == 1))
                adjacent += 1
    print(p, 'h', h, 'last depth', depth, 'A,B', a, b, 'read', trit(a, b),
          'adjacent', adjacent)


def transducer():
    states = list(product(range(9), range(3)))
    signatures = {tuple(trit(a+c, b+d) for c, d in states) for a, b in states}
    require(len(signatures) == 27)
    print('different response rows', len(signatures))


if __name__ == '__main__':
    transducer()
    for case in [[(257, 1)], [(65537, 1)], [(17, 1), (97, 1)],
                 [(17, 2), (113, 1)], [(17, 3), (97, 1)],
                 [(17, 1), (97, 1), (193, 1)]]:
        one_case(case)
