# Positive modular hyperedges: incompatible densities and sharp short-clock exclusion

2026-12-22. Extends Littlewood's modular barycenter and Shannon's signed-lag gluing, with a distinct nonnegative exact-cover mechanism. Let K be the decimal Cantor set of 6/7 tails, r=u/q in [0,1), gcd(q,10)=1. Put y_j={10^j r}.

## Two positive relations
Suppose P,Q in Z_{>=0}[X] have masses m=P(1), n=Q(1), degrees a,b, and q divides P(10),Q(10). Every P-sum at shift j is an integer, and likewise Q. If the corresponding tails lie in [2/3-e,7/9+e], then the sums lie in [m(2/3-e),m(7/9+e)] and similarly for n. If these intervals contain exactly one integer c_m,c_n, respectively, then
```
  sum_j Q_j sum_i P_i y_(i+j) = n c_m = m c_n.
```
Thus if the ratios differ, a common lift through shifts 0..a+b is impossible. The usable mass/target pairs at e=0 are (3,2),(4,3),(6,4),(7,5),(8,6); masses 1,2,5 have no integer. The threshold e can be any value strictly below the distance to the closest *excluded integer* divided by its mass, separately for each relation. For 7 and 8 this is min(5/63,1/24)=1/24. In particular dist(r,K) >= (1/24)10^(-a-b) for any such 7/8 pair, since a closer x in K has all required shifted tails within e and neither branch crosses an integer. No numerator scan is needed. This is a genuine joint certificate; separate normalized-density constraints need not be contradictory alone.

## Weighted exact-cover recursion
If S_j=sum_i P_i y_(j+i)=c at successive shifts, and b_j is the digit minus 6, then
```
 S_(j+1)=10 S_j - 6m - sum_i P_i b_(j+i),
 hence sum_i P_i b_(j+i)=9c-6m.
```
The resulting weighted hypergraph is not a signed difference graph: it imposes an exact cardinality on each window. For m=4,7,8 the target is 3,3,6; for m=3,6 the target is 0. The finite binary language is exactly the paths in the de Bruijn graph of width a with edges the length a+1 words satisfying the weighted equation. If it has no directed cycle, its longest edge path gives an exact finite combinatorial obstruction (and, via the two-digit interval [0.66,0.78), a rational digit fence). This is independent of the period of the modulus. For m=3,4,6,7 even the one-digit interval [0.6,0.8) forces the unique integer.

## A sharp example, q=611
P=1+X+6X^2, P(10)=611, mass 8. Q=2+2X+2X^2+X^3, Q(10)=1222, mass 7. The density test alone gives dist >= 10^(-5)/24. P alone is stronger for prefix length: five clean digits imply S_0,S_1,S_2 all equal 6 (two clean digits at every required shifted tail), so
```
 b0+b1+6b2=6, b1+b2+6b3=6.
```
First forces b2=1,b0=b1=0; second then has no solution. Hence no reduced rational with denominator 611 has five clean digits. This is sharp: 408/611 starts 0.6677..., uniquely attaining four among reduced numerators (replay below). For the metric, closeness <10^(-4)/45 to K would preserve five clean first digits, since the minimum distance from K to the boundary of its containing clean first-digit intervals is 1/45. Therefore dist >= 10^(-4)/45. More generally any proved prefix cutoff L gives this metric fence with exponent L-1.

## Replay: finite example and exact pair checks
```python
from math import gcd
q=611
def clean(u,q):
    seen=set(); n=0
    while u not in seen:
        seen.add(u)
        d,u=divmod(10*u,q)
        if d not in (6,7): return n
        n+=1
    return float('inf')
assert 1+10+6*100 == q
assert 2+2*10+2*100+1000 == 2*q
r=[(clean(u,q),u) for u in range(1,q) if gcd(u,q)==1]
assert max(n for n,u in r)==4
assert [u for n,u in r if n==4]==[408]
from itertools import product
assert not any(b[0]+b[1]+6*b[2]==6 and b[1]+b[2]+6*b[3]==6 for b in product((0,1),repeat=4))
```
Archive joins: [session203 rooted cover maps](../session203/rooted-cover-closure/PROOF.md) retain actual combined cover constraints rather than standalone counts; [three-weight degree gap](../01-canon/theorems/THM-2017-gmc2-three-weight-degree-gap.md) retains the weighted mixed read; [overlap weights of five-cycle orbits](../04-computation/overlap_weight_counts.py) distinguishes support from multiplicity. The new weighted hyperedge recurrence makes these mechanisms literal for decimal tails. To turn this into a pi theorem still requires a supply of approximants of the indicated denomination and quality, which has not been established.
