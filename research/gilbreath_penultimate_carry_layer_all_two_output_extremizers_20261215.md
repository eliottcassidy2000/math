# The penultimate Gilbreath address layer: exact optimizer for every two-output gap

**PROVED for the named carry-address count.** This closes the two-output optimizer at one intermediate precision; it does **not** optimize the sum of bit counts across layers or establish anything about the prime sign law.

[Euclid's reversal](https://github.com/eliottcassidy2000/math/blob/3f5a2d48e40797df5a46269c712d52edc1b35f2b/research/gilbreath_narrow_scattered_address_layer_counterexample_20261215.md) compares gaps 1 and 2. [Cauchy's mod-8 result](https://github.com/eliottcassidy2000/math/blob/2a5571ee0e7fd608e01d4039511fb3f1d307b395/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md) compares all gaps at an earlier precision. Here is the full all-gap law for Euclid's layer.

Fix depth N=2^k, k>=2. Let S(u) be the offsets 0<=v<=u whose binomial coefficient has 2-adic valuation at most k−2. The address cost C(h)=Σ_(u<N) |{0,h}+S(u)| is the formal shared bank size modulo 2^k, for two starts of gap h>=1. Put l=k−2, M=2^l, and define
```
D(h) = sum_{u=0}^{N−1} min(h−1,u).
L(h) = 2 sum_{0<=j<min(floor(h/2),M)} 2^popcount(j).
J_l(d) = sum_{d<=j<M} 2^popcount(j & (j−d))  for d>=0.
```
Then **exactly**
```
C(h)−C(1) = D(h)−L(h)−[h even] J_l(h/2).
```
Among all h>=2 the unique best gap is **2**, at every k>=2. Including h=1, the unique global best is gap 1 for k<=7 and gap 2 for k>=8.

## Proof of the formula

Euclid's full-borrow argument identifies every hole: in row u=N/2+2a, 0<=a<M, precisely the odd v=2j+1 with 0<=j<M and a a submask of j are missing. Other rows are full. With consecutive starts every row hull is filled, including the two endpoints. Replacing shifts 0,1 by shifts 0,h increases the full-row union by min(h−1,u) before the holes are deleted. This compares unions of the two full intervals and remains valid if they are disjoint.

In each exceptional row, the gaps left in the **union** come from two sources. A hole lying in only one interval is counted at the first h sites of that interval at one end, or the last h of the shifted interval. The row hole set is symmetric under v↦u−v, by binomial symmetry. Hence the total is twice the count of holes v<h, aggregated over all rows. The low index j has exactly 2^popcount(j) possible rows a; this is L(h). The remaining missing sites must be holes in *both* intervals. With odd h this is impossible. With h=2d it occurs precisely when the two odd indices j,j−d both contain a, yielding J_l(d). The boundary and overlap cases are disjoint. This proves the formula.

## Why waiting longer than two sites never helps at this layer

The binary split of the overlap gives the exact recurrence, with J_0(0)=1 and J_0(d)=0 for d>0:
```
J_l(2d)   = 3 J_(l−1)(d)
J_l(2d+1) = J_(l−1)(d) + J_(l−1)(d+1).
```
For an even shift the low digits of the two indices agree, and their two possibilities contribute weights 1 and 2. For an odd shift the low digits differ, and the two possible borrow states give the high shifts d and d+1. Thus J_l(0)=3^l and J_l(1)=(3^l−1)/2. Inductively, J_l(d)<=J_l(1) for all d>=1: positive even d give at most 3J_(l−1)(1)=J_l(1)−1; odd d>=3 give at most 2J_(l−1)(1). For l=0 every positive-shift overlap is zero.

On the other hand D(h)−L(h) strictly increases from h=2 through h=N. The increment of D from h−1 to h is N−h+1 for h<=N. An increment of L is possible only at even h<=N/2, where it is 2·2^popcount(h/2−1) <= N/2 < N−h+1. Beyond N the full expression is constant at the disjoint-interval cost, strictly above its value at h=2. Because h=2 attains the largest possible overlap subtraction, every h>2 is strictly more expensive. Finally
```
C(2)−C(1) = (2^(k+1)−5−3^(k−2))/2
```
changes sign at k=8, as in Euclid's two-gap computation. This is now an exact minimizer among **all** placements, not just a counterexample pair.

## Exact replay and boundary

For k=2..8 and every h=1..2^k, compute the intersection size of the two translated finite banks by a low-to-high-bit DP. At each bit choose the u and v bits, form w=v+h with its separate addition carry, and count the outgoing borrows in u−v and u−w separately. Keep only paths ending with all three carries zero and both borrow counts <=k−2. The intersection is zero for h>=2^k. Subtract its overlap from the h=1 overlap, since each pair has the same two raw bank sizes. All **508** comparisons match the formula. Both depths and the sites are physical Pascal addresses; no independent randomness is used.

The [wide-strip and eventual precision theorem](https://github.com/eliottcassidy2000/math/blob/a7992b113c3f315cc47b63b06acfe452fdfd92b3/research/gilbreath_wide_strip_all_precision_isoperimetry_20261215.md) concerns total bits. The negative layer gap here does not contradict it. At N=256, gap two saves 111 addresses at this layer but pays 769 more bits in the full budget through this precision. A proof of the two-output summed-bit optimum would need a bound on cumulative overlaps across the borrow states, not on each layer separately.

## Fixed valuation classes and the exact second-best placement

[Parmenides's parallel proof](https://github.com/eliottcassidy2000/each-problem/blob/5e8b8cd197d08f3b7c9de8702ce54d917719e431/gilbreath/optimal-two-start-spacing-penultimate-carry-layer.md) independently gives the global winning gap. The recurrence above also ranks the next candidates:

* Within gaps of any fixed 2-adic order s with 0<=s<=k−1, the unique best gap is 2^s. Indeed for s>=1 the overlap term is 3^(s−1) times the overlap for the odd part at reduced depth, maximized by odd part one. The cost baseline D−L is strictly increasing up to saturation. All gaps h>=N use the same disjoint bank.
* For 1<=s<=k−1 the difference at that dyadic minimizer is the closed formula C(2^s)−C(1)=(2^s−1)N−2^(s−1)(2^s−1)−(3^(k−2)+3^s)/2. This follows by summing the fringe and overlap powers of three separately.
* For k>=3, the **second-best positive even gap is 4**. For this purpose the largest J_l(d) over d>=2 is J_l(2)=(3^l−3)/2 for l>=1. Even d reduce to at most J_(l−1)(1), and odd d>=3 give at most 2J_(l−1)(1)<=3J_(l−1)(1); the case l=1 is immediate. The strict increase of D−L up to saturation forces the smallest such gap, 4. The second-best odd gap is 3 by the same baseline monotonicity.

It follows that the two best gaps in order are **(1,2) for 2<=k<=7**, **(2,1) for k=8,9**, and **(2,4) for every k>=10**. The last transition comes from C(4)−C(1)=(6·2^k−21−3^(k−2))/2, positive at k=8,9 and negative from k=10 onward. For k=2, check h=1,2,3,4 using the formula. The extra transition is invisible in an adjacent-versus-one-skip comparison and still concerns only the address layer, not total bits.
