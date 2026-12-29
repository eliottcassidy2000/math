"""Exact exponents and rigorous decimal enclosures for the two-line estimate."""
from fractions import Fraction as Q
from math import floor, ceil
from pathlib import Path
import re

def line(k):
    u = Q(2, (k-1)**2*(k+2))
    b = Q(1, 2) - Q(3*k-2, k*(k-1)*(k+2))
    return 2 + (2+2*u)/b, u/b

def display(label, lower, upper):
    s = 10**14
    a,b = floor(lower*s), ceil(upper*s)
    assert b == a+1
    print(f"{label} in [{a//s}.{a%s:014d}, {b//s}.{b%s:014d}]")

def atan(x):
    a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(28))
    return a, a + x**57/57

a, b = atan(Q(1, 5))
c, d = atan(Q(1, 239))
p0,p1 = 16*a-4*d,16*b-4*c
s = (Path(__file__).resolve().parent.parent/"cassidy_tournament_20261229"/"angle.out").read_text().splitlines()[0]
assert s.startswith("rho in [")
lo,hi = map(Q,re.findall(r"0\.\d+",s))
d0,d1 = 1-hi,1-lo
a8,b8 = line(8)
a9,b9 = line(9)
w = (a8-a9)/(b8-b9)
cross = a8-w*b8
assert w == Q(138, 5) and cross == Q(214, 35)
assert b8 > 2*d1 > 2*d0 > b9
assert a8 > 2*p1 > 2*p0 > a9
assert Q(1,2) + Q(27,208)*(2*p1-3) < 1
print(f"(A8,B8) = ({a8}, {b8}), (A9,B9) = ({a9}, {b9})")
print(f"log R/log V = {w}, A-B log R/log V = {cross}")
target0,target1 = (2*p0-cross)/(2*w),(2*p1-cross)/(2*w)
display("2 pi",2*p0,2*p1)
display("fixed allowance limiting order",cross+2*w*d0,cross+2*w*d1)
display("delta",d0,d1)
display("required loss infimum from the two lines",target0,target1)
display("margin",d0-target1,d1-target0)
assert d0-target1 > Q(1,10**6)
assert cross + 2*w*d0 > Q(6283245,10**6)
assert cross + 2*w*d1 < Q(6283246,10**6)
