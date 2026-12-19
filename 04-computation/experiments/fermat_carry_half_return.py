"""Half returns and carry budgets. Execute with python3 -B or -OB."""
from collections import deque
from math import comb, isqrt


def check(cond):
    if not cond:
        raise ArithmeticError("failed check")


def v2(m):
    return (m & -m).bit_length() - 1


def weight(x, modulus):
    return ((x - 1) ^ (3 * x % modulus - 1)).bit_count() if x else 0


def spatial(x, k, modulus):
    total = 0
    for _ in range(k):
        total += modulus < 3 * x < 2 * modulus
        x = 2 * x % modulus
    return total


def bfs(k, modulus):
    # Unit-cost steps by arbitrary signed powers of 2, independent of carries.
    dist = [-1] * modulus
    dist[0] = 0
    work = deque([0])
    while work:
        r = work.popleft()
        check(dist[r] == weight(r, modulus))
        for j in range(k):
            for t in (1 << j, -(1 << j)):
                s = (r + t) % modulus
                if dist[s] < 0:
                    dist[s] = 1 + dist[r]
                    work.append(s)
    check(-1 not in dist)


def experiment(n, exponent, factors):
    k = 1 << n
    modulus = (1 << k) + 1
    h = {pow(2, j, modulus) for j in range(2 * k)}
    check(len(h) == 2 * k)
    # The supplied prime supports certify the return by testing the quotient.
    c = exponent
    for f in factors:
        check(f > 1 and all(f % d for d in range(2, isqrt(f) + 1)))
        check(c % f == 0 and pow(3, exponent // f, modulus) not in h)
        while c % f == 0:
            c //= f
    check(c == 1 and pow(3, exponent, modulus) in h)
    z = pow(3, exponent // 2, modulus)
    if n <= 4:
        bfs(k, modulus)
        check(exponent == (modulus - 1) // (2 * k))
        check(weight(z, modulus) == 2 and z * z % modulus != 1)
    else:
        check(z not in h and z * z % modulus == 1)
        check((z - 1) * (z + 1) % modulus == 0)
        check(exponent < (modulus - 1) // (4 * k))
    # Pythagorean odd leg and modular affine orbit.
    leg = pow(3, exponent >> v2(exponent), modulus)
    for _ in range(v2(exponent) - 1):
        leg = leg * leg % modulus
    check(leg == z)
    base = 3 * pow(4, -1, modulus) % modulus
    for j in range(512):
        x = pow(3, j, modulus)
        y = z * x % modulus
        if n >= 5:
            check(x != y and x + y != modulus and (x*x - y*y) % modulus == 0)
        for a, time in [(x, j), (y, j + exponent // 2)]:
            check(weight(a, modulus) == spatial(a, k, modulus))
            check(weight(a, modulus) == weight(pow(base, time, modulus), modulus))
    print(f"F{n}: c={exponent} z={z} weight={weight(z, modulus)}")


def optimize(caps, budget):
    # Independent knapsack for the comparison offsets, including zero padding.
    values = [0] * (budget + 1)
    for cap in caps:
        values = [max(values[t + 1 - (1 << d)] + d
                      for d in range(min(cap, (t + 1).bit_length() - 1) + 1))
                  for t in range(budget + 1)]
    return values[-1]


def bounds():
    limits = [((j+1)*(j+2)).bit_length() - 1 for j in range(3)]
    check(limits == [1, 2, 3])
    a = optimize(limits + [10]*25, 728)
    b = optimize([10]*31, 238)
    old = optimize([10]*28, 728)
    check((old, a, b) == (131, 127, 95))
    check(a * 2**26 < 2**33 <= old * 2**26)
    check(comb(29, 14)*b == 7368082200 < 2**33)
    print("square offsets without and with caps", old, a, "product offsets", b)


if __name__ == "__main__":
    bounds()
    for data in [(3, 16, [2]), (4, 2048, [2]),
                 (5, 11167360, [2, 5, 17449]),
                 (6, 10293904460540160, [2, 3, 5, 17, 47, 373, 2998279])]:
        experiment(*data)
