"""Exact finite arithmetic for the 14 gap counts and the angle interval."""
from collections import Counter
from fractions import Fraction as F
from math import factorial, comb, ceil

def atan_bounds(n):
    a = sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(20))
    return a,a+F(1,41*n**41)

def cos_bounds(x):
    a = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(8))
    return a,a+x**16/factorial(16)

a,b = atan_bounds(5)
c,d = atan_bounds(239)
pi_lo,pi_hi = 16*a-4*d,16*b-4*c
r = F(49846957,50000000)
lo,hi = F(10004858688917,10**13), F(10004858688918,10**13)
assert cos_bounds(pi_lo*r/(40*lo))[1] < r
assert cos_bounds(pi_hi*r/(40*hi))[0] > r
print("C in",lo,hi)
for j in (2,15,16):
    print(j,"relative width upper bound in parts per billion",ceil((hi**j-1)*10**9))

# Coefficients of P as Laurent polynomials in the formal scale ratio.
# Keys are (dilation, exponent). Counter.update retains negative values.
terms = Counter({(0,0):1})
for a in range(1,26,2):
    terms.update({(i+1,k-a):-v for (i,k),v in terms.items()})
for i in range(14):
    assert sum(v for (j,k),v in terms.items() if j==i) == (-1)**i*comb(13,i)
for j in range(14):
    moments = Counter()
    for (i,k),v in terms.items():
        moments[k+i*(2*j+1)] += v
    assert any(moments.values()) == (j==13)
print("Vanishing even moments",list(range(0,26,2)))
print("First nonzero even moment",26)
assert [39-3*j for j in range(12,14)] == [3,0]
print("Origin exponents at Taylor indices 12,13",3,0)
print("R=M^(41/40), mass, last term, error exponents",
      F(40)-F(41,40),28-25*F(41,40),F(77,40))
