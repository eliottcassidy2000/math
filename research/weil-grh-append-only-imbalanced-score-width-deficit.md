# The exact width–deficit tradeoff for an imbalanced append-only score update

The [parallel marked update](https://github.com/eliottcassidy2000/math/blob/c7edc2279185e6395c508ab9a82200f84a739b08/research/grh-marked-append-only-exact-parallel-arrival-budget.md) fixes every new vertex at the center, so the requested old-score change must balance. The [pooled discrepancy tower](https://github.com/eliottcassidy2000/math/blob/d9684a9a298f91b7f324e54c543bac89e890b33e/research/dirichlet-grh-pooled-triangle-deficit-log-average.md) permits compensators and, with enough room, pays one squared unit per uncompensated unit. Here is the exact finite-width interpolation, with no orientation of an old edge changed.

Let an old tournament have odd order, and write d_i for its centered outdegree vector. Prescribe any integer change vector u for these old vertices, zero on any old vertex not to be changed. Put A=||u||∞ and S=Σ_i u_i. For s≥1 define
```
b = floor(|S|/(2s)),   r = |S|−2s b.
```
Then an induced extension by 2s vertices is possible exactly if s≥A. At this fixed s, the *least possible* cyclic-triangle deficit is
```
( Σ_i (d_i+u_i)² + (2s−r)b² + r(b+1)² ) / 2.
```
In particular if every new vertex is allowed absolute centered deviation at most B>0, the smallest feasible number of pairs is
```
max( ||u||∞, ceil(|S|/(2B)) ).
```
Take zero pairs if u=0. For B=0, only S=0 is feasible and the original balanced bound is recovered. If 2s≥|S| the auxiliary cost is exactly |S|, giving the unlimited-space formula. Unlike that formula, the finite tradeoff measures what happens when one cannot afford |S| separately displaced auxiliaries.

## Lower bound

Adding 2s neighbors moves the center by s, so an old score changes by at most s in absolute value. The sum of centered deviations in an odd tournament is zero; therefore the auxiliary deviations sum to −S. Among 2s integers with that sum their squared norm is minimized when all differ by at most one, by exchanging a unit between two that differ by at least two. Their optimal absolute values are b or b+1, with a common sign and precisely r larger entries. The triangle deficit identity is half the sum of the squared centered scores.

## Induced construction matching the lower bound

Deal the positive copies of old vertices and negative copies, in two independent lists, into s slots by index mod s, with both lists beginning in slot zero. Each vertex's copies are consecutive in its list, so its multiplicity ≤s ensures no slot repeats a vertex. Suppose S≥0 (the reverse case is symmetric). The number of positive minus negative items in the slots is either floor(S/s) or ceil(S/s), nonnegative: subtract the two initial-segment occupancy lists, equivalently count the residues in the interval of S indices between their endpoints.

In one slot, the current odd tournament has n=2m+1 vertices. Let a old vertices be raised and c lowered, with L=n−a−c neutral. Take two new vertices x→y. A raised vertex beats both, a lowered vertex loses to both, and every neutral old vertex beats exactly one. If exactly w of those L neutral vertices lose to x, then the two new centered deviations add to c−a and differ by 2w+1−L. Choose w nearest to (L−1)/2 in {0,…,L}. Their deviations are the two adjacent integers most nearly equal while summing to c−a. This includes L=0 (difference one). All earlier auxiliaries are neutral on every later slot, so their centered deviations remain unchanged. 

The slot total magnitudes differ by at most one; splitting each into near halves makes all 2s auxiliary magnitudes differ by at most one globally. They all have the compensating sign. This attains the lower bound. No score-order symmetry, choice of tournament witness, or relabeling of earlier vertices is required.

Example: nine named scores rise by one and no old score falls. One pair suffices with auxiliary debts 4 and 5, instead of the unlimited-space pattern of nine debts one. Two pairs cost the auxiliary square sum 21 (2,2,2,3), against 41 for one pair, while five pairs attain nine. The point is an exact checkpoint tradeoff, not an asymptotic improvement in the true prime discrepancies.

Archive parallels: [the marked parallel update](https://github.com/eliottcassidy2000/math/blob/c7edc2279185e6395c508ab9a82200f84a739b08/research/grh-marked-append-only-exact-parallel-arrival-budget.md) supplies the exact named rounds, [Ferrers-cycle corner costs](https://github.com/eliottcassidy2000/math/blob/914de315bf88818113470d29473b112584cec594/research/weil-grh-primitive-batch-corner-ferrers-cycle-cost.md) distinguish coordinate writes from vertex growth, and [the unmarked score compiler](https://github.com/eliottcassidy2000/math/blob/90b5b37391c15a6c59a6b622123ed33fbe430321/research/grh-exact-minimum-size-triangle-deficit-compiler.md) optimizes a different scalar problem without preserving the history. This tradeoff does not prove that a GRH or Gilbreath arithmetic criterion passes.
