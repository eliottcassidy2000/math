# Optimal physical support cost of a linear Rule30 orbit clock (113)
Manifest only: 000113-aes-like-t-wise-independence, tree 4dfca5dc1b4b4023bdb92caeca190fe6c36a31ce. Independent public mathematics. This extends [107](https://github.com/eliottcassidy2000/math/commit/b6970cf097f2b175ea9f7bb3b4bc1e5393f5165d) and [106](https://github.com/eliottcassidy2000/math/commit/58218ba2d93810db06cfe2339d916d5d22e957e2). Not a cryptographic analysis or stationary-center Rule30 claim.

Fix an arbitrary finite prefix topology whose quotient components all have period 2^r. A named linear clock bank consists of linear reads of the exact quotient M; it is required that their simultaneous values distinguish all times within each individual orbit. Count the total support weights of the reads (multiplicity across reads, not cardinality of their union). Then the exact minimum number of reads is r, and the exact minimum summed support cost, even allowing extra reads, is
 C_r = sum_(k=1)^r 2^(2^(k-1)+1).
For r=1,...,5 this is 4,12,44,556,131628. This is a physical support weight, distinct from the r-bit information minimum.

## Sharp individual weight lemma
Let q be an M-read with some trajectory period at least 2^k and put j=2^(k-1). Forward difference Delta acts on its linear part by the pair-sum derivative D; a constant is killed. Hence Delta^j q must be nonzero, and the linear part of Delta^(j-1) q must be nonzero. Every nonzero M-read has weight at least 4 by the local quartet kernel and the inductive pair derivative. D reduces weight by at least a factor 2, since every marked pair maps to at most one grandparent (cancellations can only decrease weight further). Thus weight(q)>=4*2^(j-1)=2^(j+1).

Equality forces weight(D^(j-1)q)=4, hence a literal single quartet; all preceding lift steps must have no collisions and exactly one retained pair over each marked grandparent. Thus equality is attained exactly by canonical J_j motif reads. Such a motif has Delta^j q=1 everywhere, Delta^(j+1)q=0, and exact period 2^k along every trajectory. This also proves a sharp minimum-support theorem for each period scale.

## Bank lower bound
Restrict one orbit to times congruent modulo 2^(k-1). There are 2^(r-k+1) distinct times there. All reads of global period less than 2^k are constant on this restricted family; an injective bank must contain at least r-k+1 reads of (at least possible) period >=2^k. Sort weights decreasing; for each k the corresponding ordered weight is at least 2^(2^(k-1)+1). Summing the forced r weights yields C_r. The pure counting argument also gives at least r bits. This is not a claim about arbitrary nonlinear or adaptively selected raw physical bits.

## Attainment
By the all-depth topology theorem a J_(2^(r-1)) motif exists, and its ancestral smaller indices give one J_(2^(k-1)) for every k. Choose those r reads. Two distinct times modulo 2^r differ first at some binary digit k-1, so their difference equals 2^(k-1) times an odd integer. The kth read toggles under shift 2^(k-1) (because shift^(2^(k-1))+I=Delta^(2^(k-1))), and returns under twice that shift. It therefore distinguishes precisely this pair regardless of the other digits or starting state. This gives an exact clock on every component. In particular a canonical time-zero within each orbit exists uniquely by requiring all r clock bits zero. The clock need not identify which component is being observed.

## Independent verification of time construction
A sequence with prescribed constant jth difference is represented as a sum of binomial(t,i) for i<=j, with coefficient one at i=j. Checked 6,000 random choices of lower coefficients at r=1,...,6; all 2^r read vectors distinct each time:
```python
from math import comb
import random
rng=random.Random(113)
for r in range(1,7):
 for _ in range(1000):
  coeffs=[]
  for k in range(1,r+1):
   j=1<<(k-1);coeffs.append([rng.randrange(2) for _ in range(j)]+[1])
  vals=[tuple(sum(a*((comb(t,i)&1) if i<=t else 0) for i,a in enumerate(c))%2 for c in coeffs) for t in range(1<<r)]
  assert len(set(vals))==1<<r
```
Shannon's final-lap quenched clause CLT retains arbitrary support overlap; here the clock bank's support *multiplicities* are essential to the stated optimum, and a union-cost optimization remains different. Roots: [least Boolean degree of periodic Collatz tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-periodic-parity-exact-minimum-mixed-clock-degree.md) analyzes actual period in CRT coordinates, not arbitrary Collatz orbits; [Artin all-ray sharp log budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-simplex-clock-all-rays-sharp-log-budget.md) prices every named scale, not just marginal measurements; [future-apex time frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-future-apex-parity-read-time-frontier.md) distinguishes number of reads and waiting horizon. Our clock theorem separates intrinsic bit count from support-weight cost.
