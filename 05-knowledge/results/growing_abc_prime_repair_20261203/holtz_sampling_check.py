"""Finite independent checks of the golden jumps, fifth-cell sidecar, and density bounds."""

from collections import defaultdict
from fractions import Fraction
from math import isqrt

from flint import arb, ctx


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def fib_pair(n, p):
    if not n:
        return 0, 1
    a, b = fib_pair(n // 2, p)
    c = a * (2*b-a) % p
    d = (a*a + b*b) % p
    return (d, (c+d) % p) if n % 2 else (c, d)


def prime_powers(limit):
    sieve = bytearray([1]) * (limit+1)
    sieve[:2] = b"\0\0"
    jumps = {}
    for p in range(2, limit+1):
        if not sieve[p]:
            continue
        if p*p <= limit:
            sieve[p*p::p] = bytes((limit-p*p) // p + 1)
        if p == 5:
            continue
        # Only the identity/nonidentity translation distinction is gauge-independent.
        a = p % 5
        b = int(a == 1 and fib_pair((p-1)//5, p)[0] != 0)
        phase = list(range(5))
        n, k = p, 1
        while n <= limit:
            phase = [(a*x+b) % 5 for x in phase]
            trace = sum(i == x for i, x in enumerate(phase)) - 1
            jumps[n] = trace * arb(p).log()
            if k in (3, 5):
                predicted = int(a == 1) * (4 if k == 5 else 4-5*b)
                require(trace == predicted, (p, k))
            n *= p
            k += 1
    return jumps


def quadrature_cells(last):
    jumps = prime_powers((last+1)**5)
    require(jumps[11].overlaps(-arb(11).log()), "11")
    require(jumps[211].overlaps(4*arb(211).log()), "211")
    prefix = arb(0)
    carry = arb(0)
    bits = []
    for j in range(1, last+1):
        a, b = j**5, (j+1)**5
        h, A, B = b-a, arb(a), arb(b)
        local = [(n, jumps[n]) for n in range(a+1, b+1) if n in jumps]
        moment = -sum(((n-a)*(b-n)*w/arb(n)**2 for n, w in local), arb(0))/2
        v = moment + h**3*prefix/(6*A**3)
        # Area from the closed form for each truncated prime-power kernel.
        area = prefix * (h*(1/A+1/B)/2 - (B/A).log())
        for n, w in local:
            t = arb(n)
            area += w * ((b-n)/t - (B/t).log() - h*(1/t-1/B)/2)
        # Independent area from integration by parts against q(t) dR'(t).
        def primitive(t):
            return -t.log() - (a+b)/t + (a*b)/(2*t**2)
        smooth = prefix * (primitive(B)-primitive(A))
        smooth += sum((w*(primitive(B)-primitive(arb(n))) for n, w in local), arb(0))
        require((smooth + moment - area).contains(0), "two cell integrals disagree")
        bound = 300000 * j*j*(j+1).bit_length()
        require(abs(v) < bound, "increment exceeds envelope")
        decision = carry + v
        require(decision > 0 or decision < 0, "unresolved bit")
        bit = 1 if decision > 0 else -1
        carry = decision-bit*bound
        require(abs(carry) < bound, "feedback error exceeds envelope")
        bits.append(bit)
        prefix += sum((w for _, w in local), arb(0))
    print(f"{last} exact-norm cells through {(last+1)**5}; signed bits {bits}")


def squarefree(n):
    for p in range(2, isqrt(n)+1):
        while n % (p*p) == 0:
            n //= p*p
    return n


def divisor_shapes():
    coeffs = {5: -1, 125: 3, 77: 4, 25*77: -2, 121: -1, 49: 3}
    row_sums = defaultdict(int)
    for n, weight in coeffs.items():
        row_sums[squarefree(n)] += weight
    direct = sum(a*b for n, a in coeffs.items() for m, b in coeffs.items()
                 if isqrt(n*m)**2 == n*m)
    require(sum(v*v for v in row_sums.values()) == direct, "squarefree Gram sum")
    require(squarefree(125) == 5 and squarefree(25*77) == 77, "kernel rows")


def exponent_bounds():
    for k, density, edge in [(3, 3, Fraction(1,6)), (4, 3, Fraction(3,8)),
                              (5, 3, Fraction(1,2)), (3, 5, Fraction(3,10)),
                              (5, 5, Fraction(1,2))]:
        # Piecewise linear density-vs-count bound only has these three endpoints.
        threshold = max(b + (min(1, density*(1-b)) - Fraction(5,2))/k
                        for b in (Fraction(1,2), 1-Fraction(1,density), Fraction(1)))
        require(threshold == edge, (k, density, threshold))


if __name__ == "__main__":
    ctx.prec = 128
    divisor_shapes()
    exponent_bounds()
    quadrature_cells(6)
