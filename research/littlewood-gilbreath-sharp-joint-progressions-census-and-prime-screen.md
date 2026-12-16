# All 49,344 sharp twelve-mark progressions, and their first 64 starts

For the leading cap-83 row and the [sharp joint cutoff 233](https://github.com/eliottcassidy2000/math/blob/04e65562417a858623d8e219083a7306ac9be3ea/research/littlewood-gilbreath-twelve-marks-frozen-versus-joint-clearance.md), there are exactly **49,344 residue progressions**. At cutoff 223, **600** have two old sites still uncovered (necessarily 105 and 120) and **48,744** have three old sites still uncovered. The possible late assignments total twenty. Every one assigns 233 to {105,338}; prime 227 uses {120,347} in 45,528 classes and {132,359} in 3,816. The most frequent late assignment uses {119,348} at 229 in addition to {120,347} and {105,338}; it occurs in 15,360 classes, only 600 of which have minimal old debt.

For each class take its least positive representative and the next 63 representatives. These are **3,158,016 disjoint starts**. Exactly **64,053** survive sieving the twelve endpoints at all primes through 2003. Every survivor has at least one endpoint that fails the strong base-two probable-prime test. Such a failure certifies compositeness, so none of these starts yields twelve prime endpoints. This does not exclude later starts or other wheel cutoffs, base classes, or patterns.

## Counting proof

Use the [22-site cover and 28-site complement](https://github.com/eliottcassidy2000/math/blob/f2672a7624e64bb91a58cf4c35b7c40ce006d3b8/research/littlewood-gilbreath-twelve-mark-joint-two-old-holes.md). Every chosen bucket must hit one complement site, the prime and complement columns must each be used exactly once, and the inside sites must each be hit at least once. Make a deterministic search by choosing an uncovered column with fewest options. For an inside column, choosing its ith eligible bucket additionally forbids all earlier buckets on that branch. This partitions by **the first selected bucket that covers the column**, so a wheel that hits an inside site twice is counted only once. For prime and complement columns, uniqueness already holds. Each complete assignment gives a distinct CRT class because a selected bucket is nonempty and determines its prime residue. The independent [joint census](https://github.com/eliottcassidy2000/math/blob/72641da12a2f26a186981d414de9387dccb7b1f5/research/gilbreath-shift-thirty-cap83-twelve-mark-233-exact-joint-census.md) gives the same class count.

## Replay

Run after the Pfull, E2, R2, D2 and x setup in the cutoff note. It uses only Python built-ins. The endpoint bound 2003 equals the end of the trial-division bank, inclusive.

```python
from collections import Counter
from math import prod,isqrt
Q = [q for q in Pfull if 83<q<=233]
R = sorted(R2)
O = sorted(R2-D2)
C = []
for j,q in enumerate(Q):
    for k,o in enumerate(O):
        if any((o-e)%q==0 for e in E2): continue
        g = tuple(v for v in R if (v-o)%q==0)
        C.append((j,k,o,g))
opts = [0]*106
cover = []
for i,(j,k,o,g) in enumerate(C):
    cols = [j,28+k]+[56+R.index(v) for v in g]
    cover.append(sum(1<<c for c in cols))
    for c in cols: opts[c] |= 1<<i

def solutions(allowed,unhit,path):
    if not unhit:
        yield tuple(path)
        return
    c = min((c for c in range(106) if (unhit>>c)&1),
            key=lambda c:(allowed&opts[c]).bit_count())
    b = allowed&opts[c]
    while b:
        bit = b & -b
        b ^= bit
        i = bit.bit_length()-1
        j,k,o,g = C[i]
        yield from solutions(allowed&~(opts[j]|opts[28+k]),
                             unhit&~cover[i],path+[i])
        if c>=56: allowed ^= bit

P0 = 267064515689275851355624017992790
M = P0*prod(Q)
crt = [(M//q)*pow(M//q,-1,q) for q in Q]
B = []
hist = Counter()
late = Counter()
for path in solutions((1<<len(C))-1,(1<<106)-1,[]):
    path = sorted((C[i] for i in path))
    H = {v for j,k,o,g in path if Q[j]<=223 for v in g}
    hist[sum(v<=335 and v not in H for v in R)] += 1
    late[tuple(g for j,k,o,g in path if Q[j]>223)] += 1
    # x + P0*t; use CRT basis for t modulo M/P0.
    T = M//P0
    t = sum((-2*o-x)*(crt[j]//P0)
            for j,k,o,g in path)%T
    B.append(x+P0*t)
assert len(B)==len(set(B))==49344
assert hist=={2:600,3:48744}
assert len(late)==20 and set(g[-1] for g in late)=={(105,338)}
assert sum(n for g,n in late.items() if g[0]==(132,359))==3816

def sprp2(n):
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    a=pow(2,d,n)
    if a==1 or a==n-1: return True
    for _ in range(s-1):
        a=a*a%n
        if a==n-1: return True
    return False

S=[]
for q in range(234,2004):
    if all(q%d for d in range(2,isqrt(q)+1)):
        u=pow(M,-1,q)
        S.append((q,u,{(-2*e*u)%q for e in E2}))
assert len(S)==253
survive=0
found=[]
for b in B:
    taboo=0
    for q,u,A in S:
        z=(-b*u)%q
        for r in A:
            i=(r+z)%q
            if i<64: taboo |= 1<<i
    for i in range(64):
        if (taboo>>i)&1: continue
        survive+=1
        y=b+M*i
        if all(sprp2(y+2*e) for e in sorted(E2)):
            found.append(y)
assert survive==64053 and not found
```

Distinct prime representatives from the same wheel are not claimed prime. The [frozen continuation census](https://github.com/eliottcassidy2000/math/blob/770dfd5be56dc50d313d6c9b4a18bd6dc9ce7dba/research/gilbreath-frozen-twelve-mark-exact-continuation-and-prefix-crossover.md) gives a separate, larger progression family with a greater modulus. This census is exhaustive exactly for joint clearance at the first possible cutoff on the fixed row.
