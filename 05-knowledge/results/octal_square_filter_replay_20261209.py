#!/usr/bin/env python3
"""Exact checks of the octal cycle inventory and the four-tap packet."""
from fractions import Fraction as Q

def square_digits(n):
    total = 0
    while n:
        n, digit = divmod(n, 8)
        total += digit*digit
    return total

cycles = set()
worst = 0
for start in range(1,148):
    seen = {}
    orbit = []
    n = start
    while n not in seen:
        assert 1 <= n <= 147
        seen[n] = len(orbit)
        orbit.append(n)
        n = square_digits(n)
    tail = seen[n]
    period = orbit[tail:]
    j = period.index(min(period))
    cycles.add(tuple(oct(a)[2:] for a in period[j:]+period[:j]))
    worst = max(worst, tail)
assert cycles == {("1",),("24",),("64",),("4","20"),("15","32"),("5","31","12")}
assert sum(map(len,cycles)) == 10 and worst == 9

scales, c = (1,4,16,64), (-64,84,-21,1)
assert all(sum(w*s**j for s,w in zip(scales,c))==0 for j in range(3))
for n in range(66*13):
    p = Q(n,13)
    directly = sum(w*max(0,s-p) for s,w in zip(scales,c))
    outgoing = (0 if p<=1 else 64*(1-p) if p<=4 else 20*p-272 if p<=16 else 64-p if p<=64 else 0)
    assert directly == outgoing
assert sum(w*(s**3) for s,w in zip((1,2,4,8),c)) == -224
print("Six octal cycles, ten positive periodic labels; maximum trapped transient nine.")
print("Three prime packets and all three canceled polynomial rows verified.")
