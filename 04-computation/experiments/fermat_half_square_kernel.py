"""Check the three-read null vectors and the full cyclic kernel."""
from math import gcd, prod


def check(condition):
    if not condition:
        raise AssertionError("half-square test failed")


def divide(a, b):
    quotient = 0
    while (shift := a.bit_length() - b.bit_length()) >= 0:
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def poly_gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return a


def word(points, length):
    bits = bytearray((length+7)//8)
    for x in points:
        bits[x//8] |= 1 << (x%8)
    return int.from_bytes(bits, "little")


def run(factors):
    m = prod(p**e for p, e in factors.items())
    half, counts = set(), [0]*m
    for x in range(1, m):
        w = x*x % m
        if x <= m//2:
            half.symmetric_difference_update((w,))
        if gcd(x, m) == 1:
            counts[w] += 1
            counts[(3*w) % m] += 1
    marks = half ^ {3*x % m for x in half}
    check(marks and not ({0} & (marks | half)))

    # Build the cyclic kernel generator directly from the chip matrix.
    a = word((x for x, c in enumerate(counts) if c.bit_count() % 2), m)
    modulus = (1 << m) | 1
    kernel, remainder = divide(modulus, poly_gcd(modulus, a))
    check(remainder == 0)

    # Reconstruct axes without the supplied factorization.
    remaining, generators, reference, balls = half.copy(), [(1 << m)-1], None, {}
    while remaining:
        seed = min(remaining)
        ball = {seed}
        for _ in range(2):
            ball |= {x for x in half if any((x-y) % m in half for y in ball)}
        size = m // gcd(m, *ball)
        step = m // size
        top = {step*x for x in range(1, size) if gcd(x, size) == 1}
        squares = ball & top
        generators.append(1 ^ word(top, m))
        if seed in marks:
            if reference is None:
                reference = squares
            else:
                generators.append(word(reference ^ squares, m))
        else:
            generators.append(1 ^ word(squares, m))
        check(size not in balls)
        balls[size] = ball
        remaining -= ball
    check(len(generators) == 2*len(factors))
    ideal = modulus
    for g in generators:
        ideal = poly_gcd(ideal, g)
    check(ideal == kernel)

    # Independent CRT oracle. Test all marks and each valuation as a graph origin.
    predicted_marks = set()
    for p, e in factors.items():
        size = p**e
        step = m // size
        shell, squares, origins = set(), set(), {}
        for x in range(step, m, step):
            u = x % size
            v = 0
            while u % p == 0:
                u //= p
                v += 1
            if v % 2 == 0:
                shell.add(x)
                if pow(u, (p-1)//2, p) == 1:
                    squares.add(x)
                    origins[v] = x
        check(balls[size] == squares)
        for seed in origins.values():
            ball = {seed}
            for _ in range(2):
                ball |= {x for x in squares if any((x-y) % m in half for y in ball)}
            check(ball == squares)
        if pow(3, (p-1)//2, p) == p-1:
            predicted_marks |= shell
            for y in shell:
                got = {x for x in marks if (x-y) % m in marks or (x+y) % m in marks}
                check(got == shell)
            check(divide(1 ^ word(shell, m), kernel)[1] == 0)
    check(predicted_marks == marks)
    print("modulus, marks, generators, rank", m, len(marks), len(generators),
          kernel.bit_length()-1)


if __name__ == "__main__":
    for factors in ({257:1}, {17:1,73:1}, {17:2,41:1},
                    {17:1,41:1,89:1}, {17:3,73:1}):
        run(factors)
