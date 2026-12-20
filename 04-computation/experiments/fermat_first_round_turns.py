"""Rational inequalities for the explicit one-round character estimate."""
from fractions import Fraction as F
from math import factorial


def check(condition):
    if not condition:
        raise AssertionError('failed rational bound')


def exp_lower(x, n):
    return sum(x**j / factorial(j) for j in range(n+1))


c = F(1317, 10000)
mu, r, C = F(1, 40000), 8192, 2**20
L = 5900000000
# log 2 > 2(1/3 + 1/(3^3*3)) by the positive atanh series.
check(2**33 * 2 * (F(1, 3) + F(1, 81)) > L)
x = ((1-c)*(1+F(1, r))/4+mu)/c
check(x < F(1648645, 1000000))
check(exp_lower((1 - F(8, 10**5) - 40/(c*L))/2, 12) > x)
check((1+F(1, r))/2 + 2*mu/c < 1)  # N^2 < D
check(exp_lower(c*L/(2*r), 1) > 2*r)  # floor loss in B^r
check(exp_lower(c*L*(F(1, 4)-F(1, 2*r)), 2) > 2*C)
check((1+F(1, 100))**(2*r) > 192*C*(1+L))
check(2*r == 128**2)
check(F(2, C) + F(101*128, 100) / exp_lower(mu*L/r, 40) < F(5, 10**6))
check(2*mu*(1+L) > 1)  # upper bound decreases with L
print("Explicit constants hold by rational inequalities.")
