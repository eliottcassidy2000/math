# Universal wheel resets: the sharp leading tradeoff between length and edits

The [centered trade compiler](https://github.com/eliottcassidy2000/math/blob/2989ec484623ff39e70ea28dc489adb6d0b3e69d/research/gilbreath-wheel-reset-bounded-additive-overhead.md) gives the sharp unrestricted length 2√D+O(1). It also determines the leading Pareto frontier when the number of sign flips is capped. For any fixed c>2, at length L=ceil(c√D), the minimum cap K that permits a reset at every entrance to every endpoint satisfies
```
K = ((c−√(c²−4))/2)√D + O_c(log D).
```
The asymptotic is over odd D. At length 2√D+O(1), any feasible cap is at least √D−O(D^(1/4)), and the centered compiler uses √D+O(1) flips.

## Lower bound from one adversarial entrance

By the usual invertible endpoint shear the problem is to realize both subset moments on an interval of L clock positions. Center the interval modulo D; since 2 is a unit, the centered first sums can be viewed as half-integers, with a common parity if L is odd. For odd L their representatives are integers. For even L, use a neighboring integral entrance so the positions are centered at 1/2 instead. If K≤floor(L/2), every subset of at most K has first sum between the sum of the K smallest and the K largest positions. Their difference is K(L−K). For the chosen integral entrance those extremal sets include only nonpositive or nonnegative terms respectively; zero may be used harmlessly. An interval of integers covering all D first residues needs width at least D−1, hence
```
K(L−K)≥D−1.
```
If K>floor(L/2) the asserted leading lower bounds already hold. Solving the quadratic inequality proves both claims, including the O(D^(1/4)) loss near the double root c=2. This strengthens a phase-zero test, where the possible first sums need not be equally constrained in both directions.

## Same trades, different fixed cardinality

Use exactly the reservations in the centered compiler: O(log D) sites for the binary square trades and a clean filler interval of O(√log D) sites. They fit at length L for c>2 since the construction already fits at length 2√D+O(1). Place them as in that proof, or retain their layout when extending the interval. Each trade has the same cardinality in its two branches; select the usual half of the filler sites, also a fixed cardinality. Let r=O(log D) be the total reserved position count and r₀≤r the actual selected count there.

Select exactly K−r₀ sites from the remaining ordered set U. Its first-sum span is the sum of its largest K−r₀ sites minus the sum of its smallest K−r₀ sites. Relative to the full interval and K selected sites, deleting r sites and changing cardinality by at most r changes this span by at most O(rL): compare the ordered extremal subsets, each replacing or dropping O(r) positions, each of relative size ≤L. This estimate is independent of entrance because all span comparisons use the same cardinality on each side. Thus the available span is at least K(L−K)−O(L log D).

The same monotone fixed-cardinality path and filler from the compiler fills every integer between the minimum and maximum, because the largest step in that path is at most the largest adjacent gap in U. That gap is controlled by the number of reserved sites, not by how many free positions were selected. The binary trades then fix the second residue without changing the first or the cardinality. For K=ceil(α√D+C_c log D) with α=(c−√(c²−4))/2, the first-sum span exceeds D−1 for large D: increasing K near α√D gains (√(c²−4)+o(1))√D per added flip. Choose the constant C_c to dominate the reservation loss. This gives the matching upper bound. At c=2 the original centered compiler selects half of its sites up to one, giving the claimed √D+O(1) upper bound whenever using its certified length.

The calculation prices sign flips relative to the all-minus path. It does not control bad intermediate labels or actual prime gaps.
