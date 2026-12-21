# One erased prime test: the two row-238 heights need eight, not 69

File [full-tape erasure frontier](gilbreath-row238-optimal-prime-sieve-single-erasure-all-observers.md) recovers every gap. Here the output is only the pair of heights, both 2. Condition on the 30-gap local window's two endpoints, 191903893 and 191904491, and the coarse bands. The exact cost is six extra primes if only extras can be erased, and eight if any one prime test (original or extra) can be erased. The smallest maximum at these optima is respectively 2702879 and 63968039.

The three one-site counterexamples have distinct sets of prime factors:
```
{29,67,283,349}
{73,2628827}
{71,2702879}
```
Each needs two hits irrespective of which original primes are reliable. With the original bank reliable these constraints suffice, since all eight local paths only vary at those sites.

When 3 is erased the replay gives additional necessary sets for individual wrong height paths:
```
A = {17,19,1201,1787,6317,159787,10100219,21322681,63968029}
B = {19,67,1201,3929,159787,10100219}
C = {907,23509,63968039}
D = {631,304127,63968039}
```
The sets A and C are disjoint and disjoint from the three demand-two sets, giving a lower bound of eight. Below maximum 63968039, C and D are disjoint, and A stays disjoint from both, so eight cannot be attained. Select 29,67,73,2628827,71,2702879,17,63968039. Replay confirms that it tolerates any single omitted prime with no height error. For loss of 3 sixteen local tapes survive, all giving the same pair; for every other single loss just one tape survives. This explains why output-specific recovery saves so many checks: it may leave harmless ambiguity.

## Reproducible verifier

```python
from math import isqrt
B=[8,4,23,11,4,8,19,4,1,7,11,8,7,7,11,3,40,3,4,15,15,4,4,15,4,11,15,4,3,2]
C=[10,6,25,13,6,10,21,6,1,9,13,10,9,9,13,5,42,5,6,17,17,6,6,17,6,13,17,6,5,2]
base={3,5,7,11,13,61,809,5897}
extra={29,67,73,2628827,71,2702879,17,63968039}
def paths(bank):
    layer=[(191903893,)]
    for b,c in zip(B,C):
        layer=[p+(y,) for p in layer for q in {b,c} for y in (p[-1]+2*q,)
               if all(y%r for r in bank)]
    return [p for p in layer if p[-1]==191904491]
def h(v):
    while len(v)>1: v=[abs(y-x) for x,y in zip(v,v[1:])]
    return v[0]
def pair(p):
    q=[(y-x)//2 for x,y in zip(p,p[1:])]
    return h(q[:-1]),h(q)
def factors(n):
    s=set()
    for d in range(2,isqrt(n)+1):
        if d*d>n: break
        while n%d==0: s.add(d);n//=d
    if n>1: s.add(n)
    return s
for lost in base|extra|{0}:
    v=paths((base|extra)-{lost})
    assert len(v)==(16 if lost==3 else 1)
    assert all(pair(p)==(2,2) for p in v)
true,=paths(base|extra)
for lost, changes in [
    (0,{140:191904409}),(0,{133:191904281}),(0,{138:191904371}),
    (3,{126:191904087,128:191904129,129:191904143,130:191904161,131:191904187}),
    (3,{129:191904147,130:191904161,131:191904187}),
    (3,{119:191903967,127:191904117}),
    (3,{127:191904117,128:191904137}),
]:
    p=tuple(changes.get(116+i,x) for i,x in enumerate(true))
    assert p in paths(base-{lost})
    assert pair(p)!=(2,2)
    print(sorted(set.union(*(factors(x) for x in changes.values()))-base))
```

This local model does not guarantee that the endpoints themselves survive a lost test in the entire prime prefix, and certifies neither prime adjacency from scratch nor the infinite conjecture.
