# A zero-offset phase is not free: six-small tail cutoff 186471

This sharpens [Transfer 480](https://github.com/eliottcassidy2000/each-problem/commit/d3e35ccb9ca0be2380b80c82b51273714dcb4166) using its actual physical phase, not the minimum over arbitrary translations. Retain its hypotheses: six speeds in [1,12], seven distinct additional positive integer speeds, a the least additional speed, and a covered live interval I of length W=1/44 at bad-comb duty 1/7. Such an interval exists by Transfer 473 if the full board is covered.

**Claim.** Every such cover has a ≤ 186471.

Suppose a ≥ 186472. The short Dirichlet bank (M=328) of Transfer 480 gives every named pair u<v a reduced relation qv=pu+r, p≥q, p+q≤7 and |r|≤43: its denominator cutoff is 33202143744/178055 <186472 and its large-transverse-period cutoff is 909216/17 <53484. Retain the physical inequality

    a mean_I J_pq(rt) ≤ 3|r| + 44(q+6)/7.

For |r|>0 the exact phase-minimized trapezoid bank at a=186472 still gives caps 33,27,21,15,14,0,7,0,0 in slope order 1,2,3,3/2,4,4/3,5,5/2,6. But zero offset forces theta=rt=0 identically. It does NOT allow the arbitrary transverse phase 1/2. For these small slopes J_pq(0)=min(p,q)/(7pq)=1/(7p), so r=0 implies a≤44p(q+6)≤1848. Consequently slopes 4/3,5/2,6 are impossible in ANY named pair, including cross pairs.

By the cross-relation consistency lemma of [Transfer 479](https://github.com/eliottcassidy2000/each-problem/commit/f51587da6d12a92a4bbcc7daf281bb25b00c4a7e), distinct base slopes form a clique for pairwise reduced ratios in R={1,3/2,2,3,4,5}. The maximal cliques containing 1 are exactly {1,3/2,3}, {1,2,3}, {1,2,4}, {1,5}. Write w_i=A_i a/L+B_i in the grid argument of Transfer 478/480. Thus L≤2, lcm(A_i)≤6, and g=1/(7 lcm(A_i))≥1/42. At least one B_i≠0 (in fact all nonbase offsets are nonzero by the preceding argument); beta=max |B_i|/A_i>0.

The two grid inequalities of 479 now give
    a≤L(12 sum_{B_i≠0} A_i / W + 4/(beta W²)) if beta W/g≤1,
    a≤210 L(3 sum |B_i| +44) if beta W/g≥1,
using F≥gW/5 in the latter.

* L=1: A_i≤5, B_i integers, beta≥1/5, sum A_nonzero≤30, sum |B_i|≤198. Hence a≤54560 or a≤133980.
* L=2: a slope-3/2 speed occurs, and its |B|≤15/2. Every slope-1 copy has |B|≤10 by |2w_(3/2)−3w_1|≤15 (subtract the base relation). All other slopes equal 3, offsets ≤21. A_i≤6, beta≥1/6 (for half-integer offset at slope 3/2 the minimum ratio is (1/2)/3, and at integer slopes the bound follows from A_i≤6). Thus sum A_nonzero≤36, sum |B_i|≤126, giving a≤130944 or a≤177240.

All four conflict with a≥186472. This is a finite first-tail certificate, not an exhaustive finite search or unrestricted Lonely Runner proof.

Exact integer replay (the trapezoid compare uses z numerator over 616):
```python
from fractions import Fraction as F
from itertools import combinations
from math import gcd,lcm
assert F(33202143744,178055)<186472
assert F(909216,17)<53484
caps={}
for p in range(1,7):
 for q in range(1,p+1):
  if gcd(p,q)!=1 or p+q>7:continue
  cap=0
  for r in range(1,44):
   z=max(0,7*r-44*(7-p-q)); h=88*q
   num=z*z if z<=h else 2*h*z-h*h
   den=616**2*p*q*r
   if 186472*num*44*7 <= (21*r+44*(q+6))*den: cap=r
  caps[F(p,q)]=cap
  assert 44*p*(q+6)<=1848
assert caps=={F(1):33,F(2):27,F(3):21,F(3,2):15,F(4):14,F(4,3):0,F(5):7,F(5,2):0,F(6):0}
R=sorted(k for k,v in caps.items() if v)
C=[set(c) for j in range(1,len(R)+1) for c in combinations(R,j)
   if c[0]==1 and all(max(x/y,y/x) in R for x,y in combinations(c,2))]
assert {frozenset(c) for c in C if not any(c<d for d in C)}=={frozenset(map(F,[1,2,3])),frozenset(map(F,[1,2,4])),frozenset(map(F,[1,5])),frozenset([F(1),F(3,2),F(3)])}
for c in C:
 L=lcm(*(v.denominator for v in c))
 assert L<=2 and lcm(*(int(L*v) for v in c))<=6
assert 12*30*44+4*5*44**2==54560
assert 210*(3*198+44)==133980
assert 2*(12*36*44+4*6*44**2)==130944
assert 2*210*(3*126+44)==177240
```

Structural crosswalk: [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) distinguishes an exact return from an arbitrary representative. [Weighted two-wing near-doubling](https://github.com/eliottcassidy2000/math/blob/fddc6b33e641bd3204764c6349477b4252833623/research/lrc14-weighted-two-wing-underdoubling-ratio-cap.md) likewise prices the actual phase rather than a translated comb. [Named subset-sum bound](https://github.com/eliottcassidy2000/each-problem/commit/816413c1593cbe49270b19dca806c80bfdc60bf3) can now work on four smaller slope charts. The unmarked minimum is a valid relaxation but not a physical realization at exact zero drift.
