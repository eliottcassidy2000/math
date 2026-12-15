# Where a fixed-exterior insertion can skip one third

The [compressed insertion count](https://github.com/eliottcassidy2000/math/blob/073e3a60ff295f2ae010f641647d3fa5ae4fb851/research/poset-fixed-exterior-insertion-subset-transfer-and-entropy-optimal-sampler.md) and [Euler's exact quantile test](https://github.com/eliottcassidy2000/math/blob/80c285243b5f08dbf5c6d09ee6baac2c186ceb98/research/poset-conditional-insertion-exact-comparison-quantiles.md) diagnose a skipped balanced region by an atom above one third. This note bounds each such atom in terms of the named block length and its actual occupancy; then it gives a way of averaging the estimates without forgetting comparator identities.

## Exact slot-capacity tail inside a block

Fix a feasible exterior order, named insertion constraints, and any fixed first-block marks as in the [source crosswalk](https://github.com/eliottcassidy2000/math/blob/e4881b42b5baf73b854afb8ea4002f4b3f97586d/research/hexagon-three-papers-marked-lattice-and-conditional-transport.md). In a constant-availability block of ℓ slots, condition on its ordered word of r≥1 inserted names, and on all other ordered block words. The assignment of those r names is a uniform weakly increasing word in the ℓ slots; equivalently, the occupancies form a uniform weak composition of r into ℓ boxes. This is exact because words and slot assignments determine the extension bijectively. Prefix constraints must first be turned into named boundaries or retained word conditions; an extra clause restricting individual interior slots would change the count.

Let I be any specified set of w slots of that block. For any one named x in its word,
```
P(slot(x) in I | block words) ≤ F(ℓ,r,w)
   = 1 − binom(ℓ−w+r−1,r) / binom(ℓ+r−1,r).
```
The numerator counts compositions avoiding I. The event for x is contained in the event that at least one point lands in I. This inequality is sharp: take I to be the first w slots and x to be the first name of the block. Its one-slot value is r/(ℓ+r−1), and the bound is at most rw/ℓ for every w by exchangeability (each slot has expected occupancy r/ℓ). Exact enumeration verified 840 interval/occupancy cases, including attainment at the first interval. The formulas are unconditional finite combinatorics.

**The heavy jump is localized.** In the conditional extension law for a fixed exterior, any slot in a block of ℓ has probability for a given name of at most s/(ℓ+s−1), where s is the number of named points. In particular, if the balanced interval is skipped, the offending slot must lie in a block of length at most **2s**: length ≥2s+1 makes every atom ≤1/3. It suffices to scan such blocks for atoms above one third; there are O(s²) candidate slots when there are O(s) named boundaries, regardless of the exterior length. The uniform size-only atom estimate is sharp at the first slot of a block for a fixed full named order. The heavy-slot test is only necessary for missing the interval, not sufficient: many heavy atoms need not straddle both thresholds.

The conditioned occupancy distribution can improve the test without scanning slots. Write P_x for the projection to subset states containing x, v and w for the usual forward and backward data at the chosen block, and A for adding one allowed name in that block. The number of completions in which the block places x and exactly r names is
```
binom(ℓ+r−1,r) · w (P_x A^r − A^r P_x) v .
```
The commutator here is entrywise nonnegative: an insertion may change x from absent to present but not the converse. Multiply each such count by F(ℓ,r,w_I), where w_I is the size of the tested part of the block, and divide by the full conditional completion count. This gives a sharper upper bound for the x-mass on those slots. It retains the number actually inserted where needed, rather than charging s everywhere.

## A common-chain criterion that is valid after averaging exterior orders

Suppose a chain y₁<⋯<y_k is among the exterior points in the original poset. Its named order is the same in every exterior slice even if its positions change. Fix a named x. For a slice σ let I_j(σ) be the slots between the consecutive chain marks y_j and y_(j+1), allowing the floor and ceiling as sentinels. For each of these intervals, split into intersections with the constant-availability blocks of σ and compute the upper bound above, summing over blocks. Call it U_j(σ), truncated to 1 if desired. Then
```
P(x is in chain gap j) ≤ E_σ U_j(σ),
```
with the true exterior marginal (proportional to its legal insertion count, not uniform over exterior orders). **If every one of these expected bounds is ≤1/3, some fixed pair (x,y_j) is globally balanced.** Indeed j↦P(x<y_j) is increasing for these very same named y_j, from the floor value 0 to the ceiling value 1, and consecutive differences are the chain-gap probabilities. A jump of at most one third cannot cross all of the allowed closed interval. This remains valid if one instead proves each bound ≤1/3 uniformly in σ. One easy sufficient per-slice test is that for each gap, its intersection with every positive-probability block for x occupies at most 1/(3s) of that block, using F≤rw/ℓ and summing with P(x is placed in the block). Neither condition is asserted for arbitrary posets.

The needed shared mark is the identity of the comparator chain, not its rank inside one exterior order. The extracted estimates can be combined across slices only while retaining that identity and the exterior weights. This is a narrow sufficient condition for the original balance problem, rather than a claim that the attached draft's exterior hypotheses force it. Under fixed-order Chowla sampling it also gives a checked mark to compare in the sampled order, but nothing arithmetic was needed for these bounds.
