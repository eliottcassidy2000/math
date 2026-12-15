"""Exhaust all ordered direction pairs and payments through width six."""
from itertools import product


def mask(j, upper, n):
    return sum(int((upper-i) & j == j) << i for i in range(n+1))


def sides(d, h):
    # d has high bit d_n. h is the tuple of bits from h_0 to h_n.
    n = len(h) - 1
    v = n
    formula = primitive = 0
    last = 0
    for j in range(n, 0, -1):
        now = (d >> (j - 1)) & 1
        if h[j-1] ^ h[j] ^ ((now ^ last) & h[j]):
            formula ^= mask(j, v, n)
        if h[j]:
            primitive ^= mask(j+1, v-now+1, n)
        last = now
        v -= now
    # Recover all n+2 vertices and check each selected height by differencing.
    full = mask(1, 0, n+1) if h[0] else 0
    left = [v]
    for j in range(1, n+1):
        if h[j]:
            full ^= mask(j+1, v+1, n+1)
        v += (d >> (j-1)) & 1
        left.append(v-j)
    for j in range(n+1):
        full ^= full >> 1
        assert ((full >> left[j]) & 1) == h[j]
    return formula, primitive


def check(n):
    count = 0
    for h in product(range(2), repeat=n+1):
        table = [sides(d, h) for d in range(1 << n)]
        for a, b in table:
            for x, y in table:
                assert (a ^ x ^ b ^ y) in (0, (1 << (n+1)) - 1)
                count += 1
    return count


def check_cardinals():
    # Pascal inversion: coefficient d of delta_j is binomial(d,j) mod 2.
    rows = [mask(d, 0, 127) for d in range(128)]
    for j in range(128):
        values = 0
        for degree in range(j, 128):
            if degree & j == j:
                values ^= rows[degree]
            cyclic = values | (values << 128)
            for m in range(8):
                length = 1 << m
                lo = (1 << length) - 1
                cap = length >> bin(degree % length).count("1")
                # rows are read at 0,-1,-2,... . Test all cyclic windows.
                assert all(((cyclic >> i) & lo).bit_count() <= cap for i in range(128))


if __name__ == "__main__":
    check_cardinals()
    print(sum(check(n) for n in range(1, 7)))

