"""Square-root masks, elliptic abscissas, and an apex attached to the regular pentagon."""
from itertools import permutations

# A root of X^5+X^4+X^2+X+1 is the reduction of zeta_11 + zeta_11^(-1).
MODULUS = 0b110111


def mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 32:
            a ^= MODULUS
    return result


def power(a, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = mul(result, a)
        a = mul(a, a)
        exponent >>= 1
    return result


def trace(x):
    value = 0
    for _ in range(5):
        value ^= x
        x = mul(x, x)
    assert value in (0, 1)
    return value


def transform(x):
    return trace(x) ^ x ^ power(x, 4)


def combine(mask, basis):
    x = 0
    for i, elem in enumerate(basis):
        if mask >> i & 1:
            x ^= elem
    return x


def pentagon_wins(i, j, mask):
    if i == 5:
        return mask >> j & 1
    if j == 5:
        return not (mask >> i & 1)
    return (j-i) % 5 in (1, 2)


def height(mask):
    return sum(all(pentagon_wins(i, j, mask) for i, j in zip(p, p[1:]))
               for p in permutations(range(6)))


def boundary(mask, step):
    return sum(((mask >> i) ^ (mask >> ((i+step) % 5))) & 1 for i in range(5))


def main():
    assert all(power(x, 31) == 1 for x in range(1, 32))
    basis = [power(2, 1 << i) for i in range(5)]
    assert len({combine(m, basis) for m in range(32)}) == 32
    assert len(set(map(transform, range(32)))) == 32
    points = [1, 1]  # common contribution from each point at infinity
    freq = {}
    for m in range(32):
        z = combine(m, basis)
        x = transform(z)
        rhs = power(x, 3) ^ power(x, 2)
        curve = trace(rhs)
        raw_curve = trace(power(z, 3) ^ z)
        assert raw_curve == ((m.bit_count() + sum((m >> i & 1) * (m >> ((i+1) % 5) & 1)
                                                  for i in range(5))) % 2)
        h = height(m)
        assert (raw_curve == 0) == (h in (15, 43))
        assert h == 15 + 5*boundary(m, 1) + 4*boundary(m, 2)
        assert (curve == 0) == (m.bit_count() in (0, 1, 4, 5)) == (h in (15, 33))
        assert transform(z ^ 1) == x ^ 1
        for twist in (0, 1):
            points[twist] += sum(mul(y,y) ^ y == rhs ^ twist for y in range(32))
        freq[h] = freq.get(h, 0) + 1
    assert points == [25, 41]
    print('theta basis', basis, 'elliptic basis', [transform(x) for x in basis])
    print('points', points, 'six-vertex path histogram', sorted(freq.items()))


if __name__ == '__main__':
    main()
