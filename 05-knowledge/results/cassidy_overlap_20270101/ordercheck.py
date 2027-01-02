"""Exact checks on moment thresholds and the preprint-dependent crossover."""
from fractions import Fraction as Q

old = Q(27, 208)
theta = 2*Q(209, 670)-Q(1, 2)
q = 2+1/theta
assert theta == Q(83, 670) and q == Q(836, 83) > 10
assert 8*old-1 == Q(1, 26) and 8*theta < 1
v = (1-Q(3, 8))/(14-Q(19, 2))
cost = Q(3, 8)+v*(q-Q(19, 2))
assert v == Q(5, 36) and cost == 1+v*(q-14) < Q(1, 2)
print("Old and new fixed budget", 2+1/old, q)
print("Old and new tenth excess", 8*old-1, 8*theta-1)
print("Height crossover, margin", v, Q(1, 2)-cost)
for p in (2, 4, 6, 8, 10):
    eta = Q(1, 2**(p+1))
    assert eta/2*(2**p-1) < 1-eta/2
    top = q if p == 10 else 2+1/old
    gain = eta/2*(top-p)/(top-2)
    assert gain > 0
    print("Order, small-band limit, large-band saving", p, eta, gain)

# The four-shift bound at the new radius threshold.
m0 = (theta-Q(1, 33))/(Q(1, 4)+theta/2-Q(3, 33))
a0 = theta*(1-m0/2)
d0 = m0/4-a0
assert (m0, a0, d0) == (Q(2069, 4887), Q(1909, 19548), Q(40, 4887))
print("Conditional band, exponent, saving", m0, a0, d0)
print("Conditional original sign exponent", a0/(1-d0))
cut = Q(41, 100)
tables = {}
for m in (4*a0, cut):
    d = m/4-a0
    tables.setdefault("HB6", []).append((3*m-1-30*d, m/2-30*d, Q(1, 90)-d))
for m in (cut, m0):
    d = m/4-a0
    b = m/2+3*d
    tables.setdefault("HB5", []).append((5*b-1-20*d, b-20*d, Q(1, 50)-d))
    for mixed in [True, False]:
        for u in ((0, d/2) if mixed else (d/2, 3*d)):
            a, b = m/2-u, m/2+u
            w = 1-2*m+18*d-(d+u if mixed else 2*u)
            if mixed:
                wb = 1-m-u+3*d
                tables.setdefault("exceptional", []).append((4*a-wb-28*d, 2*wb-b-56*d))
            h = 8*d-u
            assert 4*d-u > 0 and m/2 > 8*d
            tables.setdefault("angular", []).append((m-w-16*d, a-w/6-16*d, 5*w/6-16*d,
                                                    a+h-w/3-16*d, w/2+h-16*d))
for key, rows in tables.items():
    margins = list(map(min, zip(*rows)))
    print(key, *margins)
    assert min(margins) >= 0
assert 3*m0-1 == 33*d0 < 34*d0
