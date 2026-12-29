"""Exact checks of ball slices and thresholds, then floating derivative diagnostics."""
from cmath import exp
from fractions import Fraction as Q
from itertools import accumulate, product
from math import isqrt, pi, sin

# Deliberately coarser than the rational enclosures in angle.py
pl, pu = Q(31415, 10000), Q(31416, 10000)
dl, du = Q(30608, 10**7), Q(30609, 10**7)
assert 2*pl/(2001-2*pl) > du and 2*pu/(2080-2*pu) < dl
assert 2/(79*pu) > du
u = pu*Q(4, 100)/(2*80)  # both turns are in (80,80.04)
c = 2*u/(1-u)
assert c*(1+u)/(1-c*u) < Q(162, 100000) < dl
print("Thresholds certified for 2000, 2001, 2080, 2081 and the first harmonic.")

N = 2000
ball, square, tri = [0]*(N+1), [0]*(N+1), [0]*(3*N//2+1)
axis, diagonal = [0]*(N+1), [0]*(N+1)
side = range(-isqrt(N), isqrt(N)+1)
for x, y, z in product(side, repeat=3):
    n = x*x+y*y+z*z
    if n <= N:
        ball[n] += 1
        axis[n] += (z == 0)
        diagonal[n] += (x+y+z == 0)
for x, y in product(side, repeat=2):
    n = x*x+y*y
    if n <= N:
        square[n] += 1
# 4*(x^2+xy+y^2) >= 3*max(x^2,y^2)
r = isqrt(2*N)
for x, y in product(range(-r, r+1), repeat=2):
    n = x*x+x*y+y*y
    if n < len(tri):
        tri[n] += 1

for arr in (ball, axis, diagonal, square, tri):
    arr[:] = accumulate(arr)
for n in range(N+1):
    assert axis[n] == square[n] and diagonal[n] == tri[n//2]
    assert ball[n] == sum(square[n-z*z] for z in range(-isqrt(n), isqrt(n)+1))
    total = 0
    for s in range(-isqrt(3*n), isqrt(3*n)+1):
        Y = (3*n-s*s)//2
        if s % 3:
            diff = tri[Y]-tri[Y//3]
            assert diff % 2 == 0
            total += diff//2
        else:
            total += tri[Y//3]
    assert ball[n] == total
    if n in (80, 2000):
        print("X, ball, axis, diagonal:", n, ball[n], axis[n], diagonal[n])
print("Both slicings and central sections agree through", N)

for M in (1, 2, 3, 5, 7, 25, 80):
    t = [(2*j+1)/(4*M) for j in range(2*M)]
    coeff = [pi*(-1)**j/(2*M*sin(pi*v)**2) for j, v in enumerate(t)]
    for m in range(-M, M+1):
        total = sum(c*exp(2j*pi*m*v) for c,v in zip(coeff, t))
        assert abs(total-2j*pi*m) <= 1e-8
print("Floating diagnostic only: derivative samples agree to 1e-8 through degree 80 on the listed grids.")
