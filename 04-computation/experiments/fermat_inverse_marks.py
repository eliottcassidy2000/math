"""Inverse-bit Jacobi readings and ranks of prefix changes."""
from math import gcd, prod
from fermat_multiplicative_degree import DIVISORS, certify, coordinate


def check(b):
    if not b:
        raise ArithmeticError("inverse-mark control failed")


def jacobi(a, m):
    a %= m
    out = 1
    while a:
        v = (a & -a).bit_length()-1
        a >>= v
        if v % 2 and m % 8 in (3, 5):
            out *= -1
        if m % 4 == a % 4 == 3:
            out *= -1
        a, m = m % a, a
    return out if m == 1 else 0


def inverse_mark(n, j):
    if not j & 1:
        return int(j % 4 == 2)
    x = pow(j, -1, 2 << n)
    return 1 ^ (x >> n) ^ ((x >> (n-1)) & 1)


def rotate(w, d):
    d %= len(w)
    return w[d:] + w[:d]


def diff(w, r):
    while r:
        step = r & -r
        w = [x ^ y for x, y in zip(w, rotate(w, step))]
        r -= step
    return w


def rank(w):
    step = len(w)
    check(step and not (step & (step-1)))
    if not any(w):
        return 0
    total = 1
    while step > 1:
        step //= 2
        nxt = diff(w, step)
        if any(nxt):
            total += step
            w = nxt
    return total


def cosine():
    count = 0
    for b in range(2, 129, 2):
        for a in range(1, 129, 2):
            if gcd(a, b) > 1:
                continue
            negative = jacobi(1+(1 << a), 1+(1 << b)) == -1
            if b > 2:
                x = pow(a, -1, 2*b)
                check(negative == (2*x < b or 2*x > 3*b))
            if a > 1:
                y = pow(2*b, -1, a)
                check(negative == (4*y < a or 4*y > 3*a))
            count += 1
    print("coprime exponent pairs", count)


def merged():
    data = {}
    for n in range(3, 12):
        k = 1 << n
        p = (1 << k)+1
        labels = [(1 + pow(2, j, p)) % p for j in range(2*k)]
        signs = [int(jacobi(x, p) == -1) for x in labels]
        check(sum(signs[:k]) == k//2)
        check(jacobi(19, p) == (-1)**(n % 3 == 0))
        check(signs == [inverse_mark(n, j) for j in range(2*k)])
        t = [x & j for j, x in enumerate(signs)]
        check(rank(t) == rank(signs) == k+2)
        time = [signs[pow(3, i, 2*k)] for i in range(k//2)]
        check(rank(time) == k//4+1)
        for m in data:
            distance = k-(1 << m)
            check(rotate(diff(t, distance), distance//2) == data[m]*(k >> m))
        if n <= 4:
            half = [0]*p
            for x in range(1, (p+1)//2):
                half[x*x % p] += 1
            for x, b in zip(labels, signs):
                if x:
                    check((half[x], half[27*x % p]) == (1-b, b))
        data[n] = t
        print("n, merged, time", n, rank(signs), rank(time))


def local(n):
    k = 1 << n
    p = (1 << k)+1
    ps = DIVISORS[n]+[p//prod(DIVISORS[n])]
    check(prod(ps) == p and len(ps) == len(set(ps)))
    for q in ps:
        certify(q)
    J = 1+(1 << (k//2))
    labels = [(1 + pow(2, j, p)) % p for j in range(2*k)]
    orbit = [labels[pow(3, i, 2*k)] for i in range(k//2)]
    check(prod(orbit) * pow(J, -1, p) % p in {pow(2, j, p) for j in range(2*k)})
    ranks = []
    for q in ps:
        w = [int(pow(x, (q-1)//2, q) == q-1) for x in labels]
        tight = (q-1) % (8*k) == 4*k
        check(diff(w, 2*k-4) == [0, int(tight)]*k)
        check((rank(w) == 2*k-2) == tight)
        ranks.append(rank(w))
    print("n, local ranks", n, ranks)
    for level in (1, 2, 3):
        m = 1 << level
        funcs = [coordinate(q, m) for q in ps]

        def phase(x):
            return tuple(f(x) for f in funcs)

        B = {phase(pow(2, a, p)*pow(3, b, p)) for a in range(m) for b in range(m)}

        def hit(x):
            return int(phase(x) not in B)

        x, individual, prefix = 1, [], []
        for u in orbit:
            y = x*u % p
            individual.append(hit(u))
            prefix.append(hit(x) ^ hit(y))
            x = y
        check((rank(prefix) == k//2) == bool(hit(J)))
        check((rank(prefix) == 0) == all(not hit(y) for y in labels if y))
        check(prefix[:3] == [0, 0, hit(19)])
        if not hit(19):
            check(prefix[3] == hit(87211))
        print("depth, individual, prefix, first", level, rank(individual),
              rank(prefix), prefix.index(1) if any(prefix) else None)


if __name__ == '__main__':
    cosine()
    merged()
    for n in range(5, 10):
        local(n)

