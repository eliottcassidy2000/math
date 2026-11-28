"""Finite controls for the common binary/decimal marked cubic clock."""
from collections import Counter
from math import lcm
from random import Random

def cycles(mod, step, states):
    left = set(states)
    out = Counter()
    while left:
        start = next(iter(left))
        x, n = start, 0
        while x in left:
            left.remove(x)
            n += 1
            x = step(x) % mod
        assert x == start
        out[n] += 1
    return out

def marked(d, M):
    lo, hi = (d-1)**3 % M, (d+1)**3 % M
    assert (hi-lo) % M == 2
    return (lo+1) % M

M = 128000
good = [d for d in range(M) if ((d+1)**3-(d-1)**3-2) % M == 0]
assert good == list(range(0,M,800))
assert cycles(M, lambda d: marked(d,M), good) == {1:2, 2:3, 4:18, 8:10}
u, arr = 1, []
for _ in range(8):
    d = 84000*u % M
    assert d % 1024 == 32*u and d % 1000 == 0
    assert marked(d,M) == -4000*u % M
    arr.append(d//1000)
    u = 3*u % 32
assert arr == [84,124,116,92,20,60,52,28] and u == 1

rng = Random(278)
tested = 0
for b0 in (10,15):
    for j in range(23):
        b=max(b0,j)
        M=lcm(2**b0,10**j)
        v,w=b//2,(j+1)//2
        s,r=(b+1)//2,j//2
        D=2**v*5**w
        A=3 if b%2==0 else 3+2**(s-1)
        period=2**(s-2)*5**max(r-1,0)
        assert pow(A,period,2**s)==1
        if r: assert pow(3,period,5**r)==1
        for p in (2,5):
            if period%p==0:
                assert pow(A,period//p,2**s)!=1 or (r and pow(3,period//p,5**r)!=1)
        for _ in range(50):
            z=rng.randrange(M//D)
            d=D*z
            d1=marked(d,M)
            assert (d1-A*d) % (2**b)==0 and (d1-3*d) % (5**j)==0
            if j: assert all((((d+h)**3-(h-125*d))%(5**j)==0)==(d%(5**j)==0) for h in (-1,1))
            tested+=1
print(f"Full 128000-residue census and {tested} mixed-precision transports passed.")
