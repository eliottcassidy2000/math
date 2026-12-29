"""Rational enclosures for the period-12 model and its eight-place calibration."""
from fractions import Fraction as Q
from math import ceil, floor, isqrt

S = 10**50


def outward(lo, hi):
    assert lo <= hi
    return Q(floor(S * lo), S), Q(ceil(S * hi), S)


def atan(x):
    # Alternating partial sums with 40 and 41 terms bracket atan(x).
    assert 0 < x < 1
    lo = sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(40))
    return outward(lo, lo + x**81 / 81)


a, b = atan(Q(1, 5))
c, d = atan(Q(1, 239))
P, U = outward(16*a - 4*d, 16*b - 4*c)  # Machin's identity
assert 3 < P < U < 4


def jacobi(x):
    # Return e^x, the selected factorial sum, and a bound on either tail.
    term, total, selected = Q(1), Q(1), Q(0)
    for k in range(1, 91):
        term *= x / k
        total += term
        if k >= 3 and (k + 2) % 12 in (3, 5, 9):
            selected += term
    return total, selected, (term * x / 91) / (1 - x / 92)


ep, sp, _ = jacobi(P)
eu, su, tail = jacobi(U)
# Both sums have nonnegative coefficients. At pi the standalone sine is zero.
rho = outward(4*sp / (eu + tail), 4*(su + tail) / ep)
r = Q(99693914, 10**8)
assert r - Q(1, 2*10**8) < rho[0] < rho[1] < r + Q(1, 2*10**8)


def angle(lo, hi):
    # acos(x) = 2 atan(sqrt((1-x)/(1+x))), decreasing on (0,1).
    assert 0 < lo <= hi < 1
    m = isqrt(floor(S*S*(1-hi)/(1+hi)))
    n = isqrt(floor(S*S*(1-lo)/(1+lo))) + 1
    tmin = 2 * atan(Q(m, S))[0]
    tmax = 2 * atan(Q(n, S))[1]
    return outward(2*P*lo/tmax, 2*U*hi/tmin)


def display(name, interval):
    digits = 30
    scale = 10**digits
    lo, hi = interval
    low, high = floor(lo * scale), ceil(hi * scale)
    assert high == low + 1

    def fmt(n):
        return f"{n // scale}.{n % scale:0{digits}d}"

    print(f"{name} in [{fmt(low)}, {fmt(high)}]")


exact = angle(*rho)
rounded = angle(r, r)
display("rho", rho)
print(f"r = {r} = 0.99693914")
display("2*pi*rho/acos(rho)", exact)
display("2*pi*r/acos(r)", rounded)
display("C", tuple(x / 80 for x in rounded))


def cf_prefix(interval, digits):
    lo, hi = interval
    for a in digits:
        assert a < lo <= hi < a + 1
        lo, hi = 1/(hi-a), 1/(lo-a)


def defect(x):
    # 0 < x < 1. Alternating Taylor brackets for 1-cos(x).
    assert 0 < x < 1
    term = x*x/2
    val = term
    for k in range(2, 11):
        term *= -x*x/((2*k-1)*(2*k))
        val += term
    return val, val - term*x*x/(22*21)


for turn, label in [(exact, "rho"), (rounded, "r")]:
    lo, hi = turn
    cf_prefix(turn, [80, 25, 1, 2])
    # Both widths r, rho are in [rho[0],r]. This also tests crossed choices.
    assert 25*(hi-80) < rho[0] < r < 26*(lo-80)
    for j in (1, 25, 26):
        low = defect(2*P*j*(1-80/lo))[0]
        high = defect(2*U*j*(1-80/hi))[1]
        assert (high < 1-r) if j <= 25 else (low > 1-rho[0])
        display(f"defect({label}, {80*j})", (low, high))


def valuation(a, p):
    assert a != 0
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


a, b = r.numerator, r.denominator
assert b == 2**7 * 5**8 and b+a == 3 * 7**3 * 19 * 5107
assert b-a == 11 * 13913
# cos(n theta)=u_n/(2*(b/2)^n). The recurrence uses only integers.
prev, u, power, d0 = 2, a, b//2, b//2
for n in range(1, 2001):
    assert u % 2 and u % 5
    diff = 2*power - (-1)**n*u
    assert valuation(diff, 3) == 1 + 2*valuation(n, 3) + 2*(n % 3 == 0)
    assert valuation(diff, 7) == 3 + 2*valuation(n, 7)
    assert valuation(2*power-u, 11) == 1 + 2*valuation(n, 11)
    prev, u = u, a*u - d0*d0*prev
    power *= d0
print("Denominators and local valuations checked for n = 1..2000.")
