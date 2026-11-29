"""Match curve heights, the knot norm, and all physical apex edges in the marked cube."""
from collections import Counter
from math import comb

POLYNOMIAL = (1 << 11) - 1  # Phi_11 over F2
DIFFERENCES = (1, 2, 4, 3, 5)


def mul(x, y):
    result = 0
    while y:
        if y & 1:
            result ^= x
        y >>= 1
        x <<= 1
        if x & (1 << 10):
            x ^= POLYNOMIAL
    return result


def power(x, n):
    result = 1
    while n:
        if n & 1:
            result = mul(result, x)
        x = mul(x, x)
        n >>= 1
    return result


def trace(x, degree):
    result = 0
    for _ in range(degree):
        result ^= x
        x = mul(x,x)
    return result


def height(b):
    k = b.bit_count()
    return k*(11-k)


def mask(b):
    return (b & 31) ^ (b >> 5)


def paths(m):
    def cut(j):
        return sum(((m >> i) ^ (m >> ((i+j)%5))) & 1 for i in range(5))
    return 15 + 5*cut(1) + 4*cut(2)


if __name__ == '__main__':
    labels = list(DIFFERENCES) + [11-d for d in DIFFERENCES]
    by_mask = [Counter() for _ in range(32)]
    plus_two = 0
    for b in range(1024):
        m = mask(b)
        beta = 0
        for i,d in enumerate(labels):
            if b >> i & 1:
                beta ^= power(2, d)
        assert height(b)//2 % 2 == trace(power(beta, 33), 5)
        by_mask[m][height(b)] += 1
        for i in range(10):
            if not b >> i & 1:
                v = b | (1 << i)
                plus_two += height(v)-height(b)==2 and paths(mask(v))-paths(m)==2
    for m, distribution in enumerate(by_mask):
        w = m.bit_count()
        expected = {(w+2*r)*(11-w-2*r): (1 << w)*comb(5-w,r) for r in range(6-w)}
        assert distribution == expected
    assert plus_two == 80
    print('zero and full masks:', by_mask[0], by_mask[31])
    print('joint +2 edges:', plus_two)
