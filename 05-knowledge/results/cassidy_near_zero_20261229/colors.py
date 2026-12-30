"""Exact upper bounds on invisible neighborhood changes. Python 3 standard library."""
from collections import Counter
from fractions import Fraction
from math import ceil, comb, factorial, perm

shell = Counter(i*i+j*j+k*k for i in range(-8, 9) for j in range(-8, 9)
                for k in range(-8, 9) if 0 < i*i+j*j+k*k <= 80)
n = sum(shell.values())
assert n == 2968 and n == 53*56
f = [1] + [0]*52
for s in shell.values():
    g = [comb(s, 2*j)*comb(2*j, j) for j in range(53)]
    f = [sum(f[k-j]*g[j] for j in range(k+1)) for k in range(53)]

def prob(d):
    return Fraction(f[d]*factorial(d)**2, perm(n, 2*d))

available = n - 1 - 52 - (55 + 4*52)
assert available == 2652
derange = [1, 0]
for d in range(2, 53):
    derange.append((d-1)*(derange[-2]+derange[-1]))

def candidates(d):
    base = comb(52, d)*derange[d]
    fixed = available*comb(47, d-5)*factorial(d-1)//d
    if d == 5:
        return available//5
    return min(base, fixed)

one = n*candidates(5)*prob(5)
three = n*sum(candidates(d)*prob(d)**3 for d in range(5, 53))
roots = 3250
charts = comb(57, 4)
assert charts == 395010
assert one < Fraction(564, 1000)
assert three < Fraction(282, 10**13)
assert three*roots*charts < Fraction(363, 10000)
print("shell size multiplicities", sorted(Counter(shell.values()).items()))
print("possible gained sites per row <=", available)
print("candidate five-site sets per row <=", candidates(5))
print("candidate six-site sets per row <=", candidates(6))
print("one placement, d=5, one chart, upper bound in millionths", ceil(one*10**6))
print("three placements, all d, one chart, upper bound in 10^-14", ceil(three*10**14))
print("charts across all roots", roots*charts)
print("three placements, all d, all charts, upper bound in millionths",
      ceil(three*roots*charts*10**6))

def entropy(d):
    old = new = Fraction(1)
    for i in range(d):
        u = Fraction(comb(i, 4), comb(d-1, 4))
        old *= 57-d+(d-1)*u
        new *= 1+(d-2)*u
    return old*new

four = sum(comb(53,d)*entropy(d)*prob(d)**4/2 for d in range(5,53))
seven = sum(comb(53,d)*(56*55)**d*prob(d)**7/2 for d in range(1,53))
eight = sum(comb(n,d)*comb(n-d,d)*prob(d)**8/2 for d in range(1,53))
assert four < Fraction(21,10**9)
assert four*charts < Fraction(83,10000)
assert seven < Fraction(121,10**9)
assert eight < Fraction(93,1000)
print("four placements, one incidence, upper bound in billionths",ceil(four*10**9))
print("four placements, 395010 incidences, upper bound in millionths",
      ceil(four*charts*10**6))
print("seven placements, branch transversals, upper bound in billionths",
      ceil(seven*10**9))
print("eight placements, arbitrary 52-subsets, upper bound in millionths",
      ceil(eight*10**6))
