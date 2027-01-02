"""Rational endpoint calculations for RADIAL.md. Run with Python 3."""
from fractions import Fraction as F

theta = F(27, 208)
alpha = F(1188, 11765)
half, mid, end = F(1, 2), F(3, 5), F(2, 3)

def width(m, r):
    if 6*r <= 7*m:
        return (35*m+10*r)/112
    if 2*r <= 3*m:
        return (m+2*r)/8
    return m/2

def largest(s):
    return min(2*(1-2*s)/3, 2*(1-s/theta))

def exponent(s):
    if s <= F(1, 20):
        return (15-20*s)/56
    if s <= F(81, 832):
        return F(1, 4)
    return 1-s/theta

for m in (F(0), half, mid, end):
    w = width(m, 1-m/2)
    assert w == (m/2 if m <= half else F(1, 4) if m <= mid else (15*m+5)/56)
    print("Band, maximum width", m, w)

turn = 2*theta/(3-2*theta)
assert turn == F(9, 95)
assert F(1, 20) < turn < F(81, 832) < alpha
assert largest(F(1, 20)) == mid
assert largest(F(81, 832)) == half
for s in (F(0), F(1, 20), turn, F(81, 832), alpha):
    m = largest(s)
    w = width(m, 1-m/2)
    assert w == exponent(s)
    assert w > 2*s
    print("Height exponent, largest band, width, gap", s, m, w, w-2*s)
assert exponent(alpha) == F(201, 905)
assert exponent(alpha)-2*alpha == F(237, 11765)

# In z=s/d variables the two lower bounds meet at 1 and vanish at 2.
left = 1-F(1, 6)
right = 1-F(4-1, 4)
assert left+right == F(13, 12)
print("Overlap coefficient in units of sqrt(2)/pi", left+right)
