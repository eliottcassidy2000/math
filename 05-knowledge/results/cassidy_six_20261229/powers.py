"""Rational comparisons for the large-value calculation. Python 3."""
from fractions import Fraction as F

def line(k):
    a = F(2, (k-1)**2*(k+2))
    loss = F(3*k-2, k*(k-1)*(k+2))
    return a, F(1,2)-loss

def gain(k, s):
    a, b = line(k)
    return (s-a)/b - 2*s

def interval(x, places=15):
    t = 10**places
    n = x*t // 1
    return f"[{n}/{t}, {n+1}/{t}]"

s = F(1,40)
best = max(range(3,101), key=lambda k: gain(k,s))
assert best == 22
g = gain(best,s)
# For k >= 101 use loss < 3/k^2 and drop the positive a.
assert s/(F(1,2)-F(3,101**2))-2*s < g
print("best k for s=1/40",best)
print("a, b",*line(best))
print("gain",g)
print("spacing D exponent",g+2*s)
print("first term", -F(1,2)+78*s)
print("error exponent",77*s-g,interval(77*s-g))
print("gain at k=21,22,23",*(gain(k,s) for k in [21,22,23]))
assert -F(1,2)+78*s < 77*s-g
assert g == F(29,143850)
rho_lo = F(".996939139550014668371844851365")
rho_hi = rho_lo + F(1,10**30)
for rho in (rho_lo, rho_hi):
    beta = 2*(1-rho)
    print("target on M", interval((1+s)*beta))
    # Conservative strict improvement to the previous high cutoff.
    z = F(612172089997,10**14)
    assert z < beta
    r = z/(77-z)
    k = 6291
    a,b = line(k)
    t = r + F(10,10**14)
    print("old s at beta lower bound",interval(r,20))
    print("new s",interval(t,20))
    print("gain at new s",interval(gain(k,t),20))
    print("slack",interval(beta*(1+t)-(77*t-gain(k,t)),20))
    assert 77*t > beta*(1+t)
    assert 77*t-gain(k,t) < beta*(1+t)
