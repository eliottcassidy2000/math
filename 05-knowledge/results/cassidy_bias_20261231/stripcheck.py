"""Rational exponent checks and a finite probe of the short-difference count."""
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_right

delta = F(3,32)
lo, hi = F(5,8), F(209,200)
b = (hi+7*delta)/3
a = 1-b
checks = {
    "third derivative":lo-6*delta,
    "Q square and Q fourth":a-4*delta,
    "J fifth":F(5,2)-5*delta-3*b,
    "Z lower":1-9*delta,
    "BJ lower":F(1,2)-4*delta,
    "mixed":F(3,2)-hi-4*delta,
    "mixed with curvature":F(3,2)-hi-14*delta+2*a,
    "lower tail":27*(1-lo)-F(1,2)-80*delta,
    "upper tail":600*(hi-F(103,100))-F(1,2)-80*delta,
    "three vertices":F(1,4)-2*delta-F(3,320),
    "per extra vertex":F(1,4)-delta-F(1,320)
}
for key,value in checks.items():
    assert value > 0
    print(key, value)

# Overcount exact pairs at distance <=1/Z by rounding both square roots
# down on an integer grid and adding two units of tolerance.
K=10**18
ratio = F(0)
count = 0
for A in [16,64,256,1024]:
    for Q in [2**i for i in range(A.bit_length()) if 4**i<=A]:
        points=sorted((isqrt(K*K*A*(i+j))-isqrt(K*K*A*i))
                      for i in range(A,2*A) for j in range(Q,2*Q))
        for Z in [1,A,A*Q,A*A]:
            excess=(K*Q)//Z+2
            pairs=2*sum(bisect_right(points,v+excess)-k-1
                        for k,v in enumerate(points))+len(points)
            scale=A*Q+F(Q**6,A)+F(A*A*Q*Q,Z)
            ratio=max(ratio,pairs/scale)
            count+=1
print("spacing probes", count, "largest ratio upper",ratio)
assert ratio<20
