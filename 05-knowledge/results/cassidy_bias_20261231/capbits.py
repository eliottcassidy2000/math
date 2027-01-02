"""Rational cap, harmonic, and shifted-integer sign checks."""
from fractions import Fraction as F
from math import isqrt

theta = F(27, 208)
alpha = theta / (F(7, 30) + theta/2)
gamma = alpha * F(7, 30)
assert alpha == F(810, 1861) and 1-alpha/2 == F(1456, 1861)
assert gamma == theta*(1-alpha/2) == F(189, 1861)
assert F(3,2) < 1/alpha < F(5,2)
assert gamma < F(27,262)
assert gamma*(10-F(262,27)) == F(56,1861)
print("band, radius, height",alpha,1-alpha/2,gamma)
d = alpha/4-gamma
x = alpha/(1-d)
h = d/(1-d)
g = gamma/(1-d)
assert F(0)<h<F(1,90)
assert x/4-h == g == F(378,3695)
assert x/4-F(1,90)<g
assert (1+h)/30+x*F(3,20)<g
assert x*F(7,30) == theta*(1+h-x/2) == g
assert g < F(27,262)
print("sharp sign band, harmonic, height",x,h,g)
# floor(4 sqrt(k) - 4 s/Q) via integers, including ties
count = 0
for Q in [1,2,4,8,16,32,64,128]:
    for s in range(Q):
        for k in range(1,1025):
            a = (isqrt(16*Q*Q*k)-4*s)//Q
            assert (a*Q+4*s)**2 <= 16*Q*Q*k < ((a+1)*Q+4*s)**2
            count += 1
print("shifted floors",count)
