"""Exact certificate for the real-axis kernel bound and finite ABC controls."""

from collections import Counter
from fractions import Fraction
from math import comb, isqrt, prod
from pathlib import Path
import sys

PRIOR = Path(__file__).resolve().parent.parent / "golden_quintic_recursive_colors_20261203"
sys.path.insert(0, str(PRIOR))
from colors import beatty_counts, prefix_counts


def fib_mod(n, p):
    a, b = 0, 1
    for bit in bin(n)[2:]:
        c = a * (2 * b - a) % p
        d = (a * a + b * b) % p
        a, b = (c, d) if bit == "0" else (d, (c + d) % p)
    return a


def local(p, power):
    if p == 5:
        return 0
    if p % 5 in (2, 3):
        return int(power % 4 == 0)
    if p % 5 == 4:
        return power // 2 + 1 if power % 2 == 0 else 0
    if fib_mod((p - 1) // 5, p) == 0:
        return comb(power + 3, 3)
    return int(power % 5 == 0) - int(power % 5 == 1)


def factors(n):
    d = 2
    while d * d <= n:
        power = 0
        while n % d == 0:
            power += 1
            n //= d
        if power:
            yield d, power
        d += 1
    if n > 1:
        yield n, 1


def check_kernel():
    counts = Counter()
    negatives = 0
    for n in range(2, 4097):
        coefficient = prod(local(p, power) for p, power in factors(n))
        if coefficient < 0:
            assert n >= 11
            negatives += 1
            counts[isqrt(100 * n) - 16] -= coefficient
    r = Fraction(40, 43)
    finite = Fraction(3, 2) * sum(m * r**k for k, m in counts.items())
    ratio = Fraction(66, 65)**7 * r**10
    assert ratio < Fraction(3, 5)
    tail = 3 * 65**7 * r**624 / (1 - Fraction(3, 5))
    assert negatives == 136 and finite < Fraction(609004, 1_000_000)
    assert tail < Fraction(1, 1_000_000) and finite + tail < Fraction(2, 3)
    print("negative coefficients through 4096:", negatives)
    print("rational upper bounds rounded up in millionths:",
          -(-finite * 10**6 // 1), -(-tail * 10**6 // 1))


def abc_state(n):
    counts = prefix_counts(n)
    assert counts == beatty_counts(n)
    letters = []
    for j in range(n - 3, n + 4):
        prev, curr = beatty_counts(j - 1), beatty_counts(j)
        letters.append("ABC"[next(i for i in range(3) if prev[i] < curr[i])])
    return n % 200, tuple(c % 5 for c in counts), "".join(letters)


def check_prime_controls():
    for p, q in ((11, 165811), (211, 21011), (251, 3851)):
        assert list(factors(p)) == [(p, 1)] and list(factors(q)) == [(q, 1)]
        assert abc_state(p) == abc_state(q)
        assert {local(p, 1), local(q, 1)} == {-1, 4}
        print(p, q, abc_state(p), fib_mod((p-1)//5, p), fib_mod((q-1)//5, q))
    for p in (11, 211, 251, 3851, 21011, 165811):
        roots = [x for x in range(p) if (x**5 - 5*x**3 + 5*x - 3) % p == 0]
        assert len(roots) == 1 + local(p, 1)
        print(p, roots)


def check_power_character():
    for slope in range(1, 5):
        for b in range(5):
            perm = [(slope * j + b) % 5 for j in range(5)]
            current = list(range(5))
            initial = sum(i == v for i, v in enumerate(perm)) - 1
            for power in range(1, 21):
                current = [perm[i] for i in current]
                trace = sum(i == v for i, v in enumerate(current)) - 1
                predicted = initial + 5 * (slope == 1 and b != 0 and power % 5 == 0)
                predicted += 4 * (slope == 4 and power % 2 == 0)
                predicted += 4 * (slope in (2, 3) and power % 4 == 0)
                assert trace == predicted
    print("all 400 power characters agree")



def check_zero_bracket():
    """Bound two real critical-line values by ball quadrature plus rational tails."""
    from flint import acb, arb, ctx

    ctx.prec = 110
    coefficients = [prod(local(p, k) for p, k in factors(n)) for n in range(1, 4097)]
    r = Fraction(40, 43)
    intermediate = 16 * sum(
        abs(coefficients[n - 1]) * r**isqrt(100 * n) / isqrt(n)
        for n in range(257, 4097)
    )
    beyond = 32 * 65**7 * r**640 / (1 - Fraction(3, 5))
    cutoff = 16 * r**320 * sum(abs(a) for a in coefficients[:256])
    assert intermediate + beyond + cutoff < Fraction(45, 1_000_000)
    tail = arb(45) / 1_000_000
    c = 4 * arb.pi() / arb(5)**(arb(7) / 4)
    tol = arb(1) / 10**12
    for tau, sign in ((arb(159) / 100, 1), (arb(8) / 5, -1)):
        value = acb(0)
        for n, coefficient in enumerate(coefficients[:256], start=1):
            if coefficient == 0:
                continue
            scale = c * arb(n).sqrt()

            def kernel(x, analytic):
                if not x.real > 0:
                    return acb("nan")
                return (x * scale).bessel_k(0) * (2 * tau * x.log(analytic=analytic)).cos()

            value += 8 * coefficient * acb.integral(
                kernel, 1, 32, abs_tol=tol, rel_tol=tol,
            )
        assert sign * value.real > tail
        print("truncated real enclosure at", tau, value.real.lower(), value.real.upper())
    print("at least one critical-line zero between ordinates 1.59 and 1.60")

if __name__ == "__main__":
    check_kernel()
    check_prime_controls()
    check_power_character()
    if "--bracket" in sys.argv:
        check_zero_bracket()
