"""Finite controls for the marked prime rounding argument (standard library)."""
from fractions import Fraction
from math import isqrt


def advance(state, coefficient, axis, d):
    residual = [x + y for x, y in zip(state, coefficient)]
    sign = 1 if residual[axis] >= 0 else -1
    residual[axis] -= 2 * d * sign
    return tuple(residual), sign


def check_disk(d, steps):
    disk = [(x, y) for x in range(-d, d + 1) for y in range(-d, d + 1)
            if x * x + y * y <= d * d]
    states = {(0, 0)}
    for j in range(steps):
        axis = j % 2
        states = {advance(s, a, axis, d)[0] for s in states for a in disk}
        assert all(abs(s[axis]) <= 2*d and abs(s[1-axis]) <= 3*d for s in states)
    return len(disk), len(states)


def check_zero():
    state = (0, 0)
    signs = []
    for j in range(40):
        state, sign = advance(state, (0, 0), j % 2, 1)
        signs.append(sign)
    assert state == (0, 0) and signs == [1, 1, -1, -1] * 10


def multiply(z, w):
    return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])


def angular(z):
    square = multiply(z, z)
    norm = sum(x*x for x in z)
    return tuple(Fraction(x, norm*norm) for x in multiply(square, square))


def check_quadratic_prefixes():
    primes = (2, 3, 5, 7, 11, 13, 17)
    witnesses = {}
    for q in range(21, 50_000, 4):
        if any(q % k == 0 for k in range(3, isqrt(q) + 1, 2)):
            continue
        symbols = tuple(1 if pow(p, (q-1)//2, q) == 1 else -1 for p in primes)
        reciprocal = (1 if q % 8 == 1 else -1,) + tuple(
            1 if pow(q, (p-1)//2, p) == 1 else -1 for p in primes[1:]
        )
        assert reciprocal == symbols
        witnesses.setdefault(symbols, q)
        if len(witnesses) == 2 ** len(primes):
            return len(witnesses), q
    raise AssertionError("Missing seven-prime pattern")


if __name__ == "__main__":
    check_zero()
    z, w = angular((2, 1)), angular((2, -1))
    assert z == (Fraction(-7, 25), Fraction(24, 25))
    assert tuple(x+y for x, y in zip(z, w)) == (Fraction(-14, 25), 0)
    inputs, states = check_disk(5, 12)
    print(f"12 steps; {inputs} input coefficients; {states} final residual states.")
    print("All rounding bounds, zero control and norm-five Gaussian phases verified.")
    count, last = check_quadratic_prefixes()
    print(f"All {count} sign patterns through 17 occur by prime conductor {last}.")
