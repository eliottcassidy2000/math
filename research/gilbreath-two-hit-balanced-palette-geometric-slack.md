# A balanced prime palette can require strictly more room than its largest guard

Euler’s [equal-sum palette certificate for the first long rainbow cycles](https://github.com/eliottcassidy2000/math/blob/46bb68c635dbd9b53dbcdec2ea8dd546c9065e0a/research/gilbreath-two-hit-balanced-palettes-sharp-spans-12-18.md) gives the sharp lower cutoff for those examples. Here is the next test, valid for every number of guard pairs: a cheap local obstruction and an exact formula for the extra span that an entire prescribed palette needs.

## The normalized chart

Take a set of 2k distinct primes in one mod-6 class, and let M be the largest. Replace each length q by its deficit (M−q)/6. An alternating palette partition is two disjoint k-subsets of deficits A,B of the same sum, with 0∈A. Place the edge of length M first. In units of six, let the left slot coordinates be x_i and the right slots be M−6y_i in ordinary odd-slot indices (the actual left slots are 6x_i). Fix x_0=y_0=0. If the cyclic edge-sum order is a_0=0,b_0,a_1,b_1,…, then it forces
```
x_(i+1)=b_i−y_i,    y_(i+1)=a_(i+1)−x_(i+1).
```
Closure is automatic by the equal sums. A word is simple on each shore iff both coordinate lists have no repetition. For this order put m_L=min x_i, m_R=min y_i. Its exact span is
```
W = M−6(m_L+m_R).
```
It is usable in the two-hit geometry iff W<2 min(q) and its actual slots avoid filling every residue at each fixed wheel prime. Indeed the physical translation by −6m_L keeps all edge lengths unchanged. If all lengths exceed half the resulting width, every left vertex is below its midpoint and every right vertex above it; conversely no larger window can rescue a failed half-span inequality. Wheel admissibility is translation invariant. This yields an exact finite minimization over alternating orders, while detecting duplicate vertices and the wheel before certifying any word.

## A constant-time lower bound after the two maximal deficits are known

For any deficit a∈A, its left and right vertices each meet an edge from B, of deficits b_1 and b_2, which are distinct. Thus its left coordinate is at most b_1−m_R and its right-deficit coordinate is at most b_2−m_L. It follows that
```
W ≥ M + 6 max(0, max(A)−B_(1)−B_(2), max(B)−A_(1)−A_(2)),
```
where subscripts (1),(2) denote the two largest values. The same argument is symmetric between the alternating halves. This works before enumerating any vertex orders.

## Sharp prime counterexample

At M=163 take the palette {97,127,139,151,157,163}. All labels are in one mod-6 class and exceed half of both 163 and 169. The deficits are {0,1,2,4,6,11}. The *only* balanced split with 0∈A is A={0,1,11}, B={2,4,6}, since the other two A entries must sum to 12. The deficit 11 cannot fit against the two largest opposing values 6 and 4, so the lower bound gives W≥169. The cyclic word 0,163,12,169,30,127 realizes this exact palette at W=169 and is admissible after wheel 3,5,7,11 (it occupies respectively 2,4,4,6 residue classes). Therefore the balancing test passes at 163 but the geometric test needs six additional slots. This distinguishes equality of the alternating charge from the existence of a same-window embedding, even without any prescribed prime slots.

The [square-sum endpoint mark](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) suggests keeping the extremal endpoints, the [phase-cut pentagon](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguishes closure from its cost, and the [marked Collatz rectangle](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) suggests tracking a first-hit constraint on the actual partial-sum path. This is local guard geometry, not a verdict on fold 40 or Gilbreath.
