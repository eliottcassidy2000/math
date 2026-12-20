"""Actual powers of three and two interleaved tripling tests at fixed L."""

from math import isqrt


def require(ok):
    if not ok:
        raise AssertionError("half-return control")


def parameters(n):
    k = 1 << n
    p = (1 << k) + 1
    j = (1 << (k // 2)) + 1
    length = (p - 1) // (4 * k)
    z = pow(3, length, p)
    return k, p, j, length, z


def h(r, p):
    x = r % p
    require(x)
    return (x - 1).bit_count() & 1


def w(r, p):
    # Signed weight by the spatial carry identity.
    return ((r % p - 1) ^ ((3 * r) % p - 1)).bit_count()


def comparison(r, p, j, z):
    return h(z * r, p) ^ h(j * r, p)


def step(r, p, j, z):
    u = comparison(3 * r, p, j, z) ^ comparison(r, p, j, z)
    require(u == ((w(z * r, p) ^ w(j * r, p)) & 1))
    return u


def prime_cases():
    for n in (3, 4):
        k, p, j, length, z = parameters(n)
        require(all(p % t for t in range(2, isqrt(p) + 1)))
        for r in range(1, p):
            require((h(z*z*r, p) ^ h(r, p)) == 1)
            require(step(r, p, j, z) == 0)
            require(comparison(r, p, j, z) == comparison(1, p, j, z))
        # Directly XOR every single carry of one block at each of 12 ranks.
        x = 1
        for i in range(12):
            y = x
            v = 0
            for _ in range(length):
                v ^= w(y, p) & 1
                y = 3*y % p
            require(y == z*x % p and v == (h(y, p) ^ h(x, p)))
            require(w(x, p) % 2 == 1 - (i % 2))
            x = y
        print("prime", n, p - 1, "starts")


def full_cycle():
    k, p, j, length, z = parameters(5)
    require(641 * 6700417 == p)
    b = 5 * 17449
    require(all(17449 % i for i in range(2, isqrt(17449) + 1)))
    require(pow(z, b, p) == 1 and b < length // (4*k))
    require(all(pow(z, b // t, p) != 1 for t in (5, 17449)))
    a = z * pow(j, -1, p) % p
    reads = [[], []]
    counts = [0, 0]
    x = y = 1
    for i in range(2*b):
        bit = h(x*z, p) ^ h(x, p)
        reads[0].append(bit ^ (i & 1))
        reads[1].append((w(x, p) ^ i) & 1)
        if i < b:
            for index, seed in enumerate((1, j)):
                r = seed * y % p
                edge = step(r, p, j, z)
                counts[index] += edge
                t = (1, j)[(i + index) % 2]
                require(edge == step(x * t % p, p, j, z))
        x, y = x*z % p, y*a % p
    for bits in reads:
        require(sum(bits) == b and all(x != y for x, y in zip(bits, bits[b:])))
    require(all(s % 2 for s in counts))
    print("F5 odd order", b, "ones", *(sum(row) for row in reads),
          "edge counts", *counts)


def prefixes():
    for n in range(3, 13):
        k, p, j, length, z = parameters(n)
        g, b, e, f = [], [], [], []
        x = 1
        for i in range(64):
            g.append(w(x, p) % 2)
            b.append(comparison(x, p, j, z))
            e.append(step(x * (j if i % 2 else 1), p, j, z))
            f.append(step(x * (1 if i % 2 else j), p, j, z))
            x = x*z % p
        require((n < 5) == all(x == 1 - i % 2 for i, x in enumerate(g)))
        require((n < 5) == (not any(e) and not any(f)))
        if n == 9:
            require(len(set(b[:12])) == 1 and any(e[:12]))
        print(n, "first raw miss and two edges",
              next((i for i, x in enumerate(g) if x == i % 2), None),
              *(row.index(1) if 1 in row else None for row in (e, f)))


if __name__ == "__main__":
    prime_cases()
    full_cycle()
    prefixes()
