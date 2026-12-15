# A local piece budget for a predetermined Gilbreath pivot

The [equal-hull pivot formula](https://github.com/eliottcassidy2000/math/blob/27602673a1abbef8118440fc4ec17cdc680e191f/research/gilbreath-same-hull-pascal-pivot-distance-bound.md) locates an odd pivot in either endpoint collar. Here is a corresponding finite-slice budget. It gives a sharper exponential base near a shallow collar, without replacing the analytic cost of the prime tuple.

Vary one prime coordinate, keeping all others fixed. In the half-gap row this marks two neighboring gap positions (one at a hull endpoint). Within the cone of a chosen depth-d root retain just the gates with both children dependent on one or both marked positions. Call their number B. Gates with one dependent child may still bend the slice; their count is not B. For a marked pair at positions k−1,k relative to the root's gap interval [0,d], with 1≤k≤d, at row t the possible dependent cells form the interval [max(0,k−1−t),min(d−t,k)]. Therefore the number of retained two-child gates at row t+1 is that interval's cardinality minus one, clipped at zero. In particular B≤d·min(k,d+1−k), and this exact sum makes the collar effect explicit. The proof is just intersecting the forward dependency interval with the backward root cone.

More useful for the one-variable sieve is a piece bound at each individual root. Let F(t,j) be the number of affine pieces of the cell in row t at offset j, with one piece for every initially affine gap and for each unmarked cell. Then
```
F(t+1,j) ≤ 2(F(t,j)+F(t,j+1)−1).
```
If a child is constant this is F(t+1,j)≤2F(t,affected child). Indeed two sorted sets of breakpoints refine to at most their two sizes minus one, and each affine difference can have at most one new zero. Put G=F−1, keep G=0 on unmarked cells, and compare on dependent cells with G(t+1,j)≤2G(t,j)+2G(t,j+1)+1. For a root whose interval starts at 0, unwind:
```
F(d,0) ≤ 1+Σ_(q=0)^(d−1) 2^q Σ_(j=0)^q binom(q,j)
                                      1{[j,j+d−q] meets the initial marks}.
```
For the mark pair {k−1,k} the inner sum is at most Σ_(j≤k) binom(q,j), and by reflection also the bound with k replaced by d+1−k. A single endpoint mark gives exactly the previous upper 2^d. For a fixed collar index c this is O_c(2^d(d+1)^c), not 4^d. For varying c one can retain the displayed truncated binomial sum rather than treating all paths as active.

For a same-hull comparison use the actual odd pivot location from the previous note and apply the bound to its at most four fold roots (roots that miss the pivot are constant); refine their breakpoint lists once. A dyadic unit slope then holds on all those pieces by the [predetermined pivot criterion](https://github.com/eliottcassidy2000/math/blob/70842109bcf77870c39acdea7ffbf3ad04fc31d2/research/gilbreath_dyadic_same_channel_predetermined_odd_pivot_20261215.md). For a fixed collar the near-residue sieve can thus use a polynomial times 2^D as the incomplete-piece cost instead of 4^D. This is a formal bound on real sweeps and not a proof that a near-wall prime actually has small gaps. The [endpoint tent](https://github.com/eliottcassidy2000/math/blob/2a96032ee185071839f497516adae6d9ae6cdc05/research/gilbreath_endpoint_piece_count_sharp_exponential_tent_20261215.md) shows why the 2^D factor cannot be removed from the arbitrary-tape statement.
