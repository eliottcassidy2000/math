"""Certify one cyclic Boolean rule per Fermat circle without materializing a large ring."""
from math import isqrt, prod


def remainder(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def polynomial_gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def x_power(exponent, divisor):
    result = 1
    for bit in bin(exponent)[2:]:
        squared = 0
        v = result
        while v:
            low = v & -v
            squared |= low*low
            v -= low
        result = remainder(squared, divisor)
        if bit == '1':
            result = remainder(result << 1, divisor)
    return result


def prime(n):
    if n < 2 or (n%2 == 0 and n != 2):
        return False
    return all(n % p for p in range(3, isqrt(n)+1, 2))


def certificate(m, center, offset, factors):
    n = (1 << m) + 1
    support = (0, center-offset, center, center+offset, 2*center)
    assert len(set(support)) == 5 and 2*center < n
    rule = sum(1 << i for i in support)
    f = polynomial_gcd(rule, x_power(n, rule)^1)
    assert f.bit_length()-1 == 2*m
    # Rabin irreducibility: 2*m is a power of two, so there is one proper prime divisor to test.
    assert m & (m-1) == 0 and x_power(1 << (2*m), f) == 2
    assert polynomial_gcd(f, x_power(1 << m, f)^2) == 1
    assert prod(factors) == n and all(prime(p) for p in factors)
    assert x_power(n, f) == 1
    assert all(x_power(n//p, f) != 1 for p in set(factors))
    radius = decoder_radius(n, m, center, rule, f)
    print(f'N={n} support={support} polynomial={f:#x} image_dimension={n-2*m} decoder_radius={radius}')


def divide(a, b):
    q = 0
    while a.bit_length() >= b.bit_length():
        shift = a.bit_length()-b.bit_length()
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def multiply(a, b):
    result = 0
    while b:
        low = b & -b
        result ^= a << (low.bit_length()-1)
        b -= low
    return result


def inverse_mod(a, modulus):
    x, y = modulus, a
    v, w = 0, 1
    while y:
        quotient, rem = divide(x, y)
        x, y = y, rem
        v, w = w, v ^ multiply(quotient, w)
    assert x == 1
    return remainder(v, modulus)


def decoder_radius(n, m, c, w, f):
    # (X^N+1)/f modulo W can be computed in a ring of degree 2c+2m.
    h, rem = divide(x_power(n, multiply(w, f)) ^ 1, f)
    assert not rem
    inv = inverse_mod(h, w)
    for r in range(max(0, n//2-m-c+1), n//2-m+1):
        q0 = remainder(multiply(x_power(c+r, w), inv), w)
        if q0.bit_length()-1 <= 2*(r+c)-(n-2*m):
            return r
    raise AssertionError('upper bound on the linear radius failed')


def narrowest_composite():
    m = 32
    n = (1 << m)+1
    # A degree-64 primitive norm polynomial is reciprocal. A five-tap one is on this list.
    def full_order_rule(taps):
        f = sum(1 << j for j in taps)
        return (x_power(n, f) == 1 and x_power(1 << (2*m), f) == 2
                and polynomial_gcd(f, x_power(1 << m, f)^2) == 1
                and all(x_power(n//p, f) != 1 for p in (641, 6700417)))
    assert all(not full_order_rule((0, m-i, m, m+i, 2*m)) for i in range(1, m))
    assert full_order_rule((0, 14, 31, 32, 33, 50, 64))
    print('first composite Pareto optima (radius, taps): (32, 7) and (33, 5)')


if __name__ == '__main__':
    for row in ((2,2,1,(5,)), (4,4,1,(17,)), (8,8,5,(257,)), (16,16,5,(65537,)),
                (32,33,7,(641,6700417)), (64,64,29,(274177,67280421310721))):
        certificate(*row)
    narrowest_composite()
