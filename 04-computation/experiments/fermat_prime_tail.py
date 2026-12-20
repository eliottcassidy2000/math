"""Rational margins for the prime tail in the height pairing."""
from fractions import Fraction as F
from math import factorial


def check(test):
    if not test:
        raise AssertionError("failed prime tail bound")


def lower(x, m=40):
    return sum(x**i / factorial(i) for i in range(m+1))


def upper(x, m=40):
    check(0 <= x < m+2)
    return lower(x,m) + x**(m+1) / factorial(m+1) / (1 - x/(m+2))


L, r, C = 5950000000, 7500, 2**64
c, mu = F(1317, 10000), F(292, 10**7)
check(2**33 * 2 * sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(4)) > L)
check((1+F(1, r))/2 + 2*mu/c < 1)
check(lower(L*(c-F(1,2*r)), 1) > 4*r)
check(lower(c*L*(F(1,2)-F(1,2*r)), 4) > 4*r*C)

ratio = ((1-c)*(1+F(1,r))/4+mu) / c
check(lower((1 - F(31, 10**6) - 40/(c*L))/2) > ratio)

# gamma <= H_200 - log(200) < 0.58.
harmonic = sum(F(1,j) for j in range(1,201))
check(upper(harmonic - F(58,100)) < 200)
check(upper(F(58,100)) * 500 * (1+F(1,500000)) < 3*300)
check(upper(F(500,r)) < F(107,100))
check(1/(1-F(107,500)) < F(13,10))
check(F(13,10)*F(107,100)*F(500,r) < F(93,1000))
check(300**2*upper(F(186,1000)) < 110000)

check(2*mu*(1+L) > 1)
check(F(1011,1000)**(2*r) > 512*r*C*(1+L)*(2*r)**7)
check(F(2,C) + F(1011,1000)/lower(mu*L/r,80) < F(9,10**11))
check(110000*F(9,10**11) < F(11,10**6))
print("Rational checks passed for the cutoff exp(500) and mass 1e-5.")

# Shorter multipliers. Check all projected dimension cases and logarithmic ratios.
for h, t1, b1, t2, b2 in [
    (3, F(2,3), 1012, 1-c, 1317),
    (4, F(2,5), 607, F(1,2), 759),
    (5, F(2,5), 607, (1-c)/2, 660),
    (6, F(2,7), 434, F(1,2), 759),
    (7, F(2,7), 434, F(4,7), 867),
]:
    check((1-c)/(h-1) <= t1)
    check(all(F(2, 2*h-j) <= t1 for j in range(3,h+1,2)))
    for t, digits in ((t1,b1), (t2,b2)):
        b = F(digits, 10000)
        check(b <= c)
        check((t*(1+F(1,r))/4+mu)/b <= ratio)
        check(lower((1-F(31,10**6)-40/(b*L))/2) > ratio)
print("All mixed-label and common-label cutoffs passed.")
