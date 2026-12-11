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
    print(f'N={n} support={support} polynomial={f:#x} image_dimension={n-2*m}')


if __name__ == '__main__':
    for row in ((2,2,1,(5,)), (4,4,1,(17,)), (8,8,5,(257,)), (16,16,5,(65537,)),
                (32,33,7,(641,6700417)), (64,64,29,(274177,67280421310721))):
        certificate(*row)
