# One pooled residue or five named pair tests for the Selfridge shadow

Follow [Parmenides's pair-overlap pool](https://github.com/eliottcassidy2000/each-problem/blob/92ab49e6ae8d6326e7a4c149dc19d2fde7e24337/sierpinski-78557/pair-overlap-pool-and-contiguous-readout.md) and our [exact 30-class arithmetic shadow](sierpinski-78557-exact-arithmetic-rule90-shadow-fiber.md). This compares the 78557 cover with the 29 false candidates sharing its two-step Rule 90 color shadow, not all Sierpiński candidates.

## Minimal modulus of a single pair-count pool

The actual pair count U is 13. The distinct absolute differences of the other pair counts from 13 are {1,3,4,5,8,9,13,15,16,19,20}. Thus modulo 6 already separates the true cover from all 29 aliases, and no modulus 2,3,4,5 does. The smallest dyadic modulus is 32, since a difference 16 occurs. CRT of mod 2 and mod 3 retains exactly the needed pooled count. The statistic is still a pooled arithmetic count, not a cheap physical phase query; the residues do not certify coverage outside this finite fiber.

## Fixed named pair tests

A query asks whether two named prime guard residue classes intersect (equivalently their intersection size, since compatible classes have fixed lcm period). On the seven-prime board there are 21 available pair tests, at most one read per named pair. The exact minimum to distinguish the true cover from every other shadow alias is five clean pair reads or nine reads with one flagged erasure. One wrong answer cannot always be corrected even using all 21.

Denote a pair by its two primes. The minimal difference supports from the 29 candidates, with supersets removed, are:
A={3:7,3:73}
B={3:13,3:37,7:13,37:73}
C={3:13,3:19,3:37,5:19}
D={3:5,3:13,3:19,3:37}
E={5:7,5:19,5:73}
F={3:5,3:19,7:13,37:73}
G={3:5,5:19}
H={3:19,5:19,7:13,37:73}
I={5:13,5:37}.

A,B,G,I are disjoint. Four reads would therefore pick exactly one from each. E would force the G choice 5:19. D then requires the B choice 3:13 or 3:37, which leaves F unhit. So five reads necessary. A witness is {3:5,3:7,3:13,5:13,5:19}.

For one erasure each minimal support needs two reads. A,G,I force six specified reads, B at least two additional ones, and E requires an extra from {5:7,5:73} outside all those sets. Nine suffice, e.g. {3:5,3:7,3:13,3:73,5:7,5:13,5:19,5:37,7:13}. Some difference supports have exactly two pair positions, so a single lie already admits an ambiguous transcript when those two bits are changed one per hypothesis. This lower bound holds even with adaptive no-reread use of the 21 tests.

## Replay

```python
from itertools import combinations,product
P=[3,5,7,13,19,37,73]
E=list(combinations(range(7),2))
R=[(a,b)+tail for a,b in product(range(3),range(5))
   for tail in [(5,11,8,6,72),(3,11,11,6,9)]]
t=tuple(78557%p for p in P)
def c(r):
    h=[{i for i in range(36) if (x*pow(2,i,p)+1)%p==0}
       for p,x in zip(P,r)]
    return tuple(len(h[i]&h[j]) for i,j in E)
v=c(t);U=sum(v)
W={frozenset(j for j,(x,y) in enumerate(zip(c(r),v)) if x!=y) for r in R if r!=t}
V={w for w in W if not any(z<w for z in W)}
assert U==13
assert {abs(sum(c(r))-13) for r in R if r!=t}=={1,3,4,5,8,9,13,15,16,19,20}
assert len(V)==9 and min(map(len,V))==2
active=set().union(*V)
for d,k in [(1,5),(2,9)]:
    works=lambda K: all(len(K&w)>=d for w in V)
    assert not any(works(set(K)) for K in combinations(active,k-1))
    assert any(works(set(K)) for K in combinations(active,k))
```
This is a named relational second-moment analogue of the [four-tournament Gram obstruction](shannon-helson-four-tournament-unit-phase-gram-exact-threshold.md) and [cube contact face incidence](shannon-cross-polytope-40-contact-square-incidence-hamming.md). It does not use the Helson analytic claim or infer arithmetic primality from the finite guard board. The 7 individual raw phase reads, two OR rectangle pools, single count residue and five named pair intersections are genuinely different readout models.
