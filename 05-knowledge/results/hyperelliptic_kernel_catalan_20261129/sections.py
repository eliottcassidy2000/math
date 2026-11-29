"""Verify the displayed F2(t) section and reproduce its bounded rational-function search."""
from argparse import ArgumentParser


def multiply(a, b):
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
    return value


def square(a):
    return sum(1 << (2*i) for i in range(a.bit_length()) if a >> i & 1)


def remainder(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def gcd(a, b):
    while b:
        a, b = b, remainder(a,b)
    return a


def section_equation(p, q, r):
    q3 = multiply(q, square(q))
    return square(r) ^ multiply(q3,r) ^ multiply(p,square(p)) ^ (square(q3) << 11)


def linear_table(q, max_degree):
    q3 = multiply(q,square(q))
    basis = {}
    for j in range(max_degree+1):
        u, v = (1 << (2*j)) ^ (q3 << j), 1 << j
        while u.bit_length() in basis:
            w, x = basis[u.bit_length()]
            u ^= w
            v ^= x
        if u:
            basis[u.bit_length()] = u, v
    return basis


def solve(target, basis):
    r = 0
    while target:
        step = basis.get(target.bit_length())
        if step is None:
            return None
        w,x = step
        target ^= w
        r ^= x
    return r


def first_section():
    for d in range(4):
        for q in range(1 << d, 2 << d):
            table = linear_table(q, 6+3*d)
            base = square(multiply(q,square(q))) << 11
            for p in range(1 << (5+2*d)):
                if gcd(p,q) != 1:
                    continue
                r = solve(multiply(p,square(p)) ^ base, table)
                if r is not None:
                    return p,q,r
    raise ValueError('no section in the search window')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--search', action='store_true')
    args = parser.parse_args()
    p,q,r = 1561,14,49561
    assert gcd(p,q) == 1 and section_equation(p,q,r) == 0
    if args.search:
        assert first_section() == (p,q,r)
    for tag,f in [('p',p),('q',q),('r',r)]:
        print(tag, [i for i in range(f.bit_length()) if f >> i & 1])
    print('polynomial identity verified')
