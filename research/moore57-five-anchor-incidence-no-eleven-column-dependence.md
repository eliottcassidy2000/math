# Near-minimal dependencies of the five-anchor incidence bank

This sharpens the linear step of the [named noisy grid-margin repair](https://github.com/eliottcassidy2000/math/blob/b2e0525fd70958f5749fc777a22ecf8c48546f3e/research/moore57-support90-two-shore-noisy-margin-repair.md). All assertions about Moore-57 are conditional on the 90-site equality layout. The underlying lemma is about any linear uniform set system (distinct blocks meet in at most one point), and works for real, not merely ±1, coefficients.

**No real incidence dependence has support exactly eleven** in a linear five-uniform system. Thus if a specified set of at most eleven erased packet labels contains no complete five-by-five transversal, the shared-grid syndrome determines that slice uniquely. This works independently on both sign banks; the analogous error/erasure criterion applies to the *union of the two competing fault supports*. The ten-column transversal remains a true obstruction to the standalone linear repair step. In general the next support size, twelve, is attainable without any ten-column dependence.

## A coefficient-sign gap valid in every uniformity

Let the uniformity be r≥2. In any real dependence with all named coefficients nonzero, both signs occur and each needs at least r blocks: the r points of each block must be covered one at a time by opposite blocks. Suppose exactly r positive blocks and r+s negative blocks, with 1≤s<r. Then

```
s >= ceil((r+1)/2).
```

Every negative block meets every positive block, with a different point for each, because its r points must be covered by those r positives. Consequently the positive blocks are disjoint: a shared point between positives would have to lie in some negative block, but that negative block would then have one point doing the work of two and could not cover all r points. Regard the r positives as rows and the negatives as transversal blocks.

Each row receives r+s incidences across its r points, with at least one singleton since r+s<2r. In absolute values let its coefficient be a_i. A negative coefficient is at most each a_i, since its transversal visits every row. At a singleton in row i its coefficient is exactly a_i. Therefore all a_i equal the same a. A negative block is a singleton in all rows or in none according as its coefficient equals a or is strictly smaller. At most 2s blocks can be nonsingleton, since each row has total excess s above one incidence per point and every nonsingleton point uses at most twice its excess many slots.

Each row has at least s pairs of nonsingleton blocks meeting at a point, by binom(d,2)≥d−1. No pair can be repeated in another row. Thus r·s≤binom(2s,2), which proves the formula. At s=0 the two families are the familiar full r-by-r transversal.

For five-blocks this rules out both the 5+6 and 5+7 sign splits. In particular a twelve-column dependence must split 6+6. Take rows and columns of the 6×6 board with its diagonal removed as an example. These are twelve five-sets, and every point lies in exactly one row and column. The incidence equations at the points force the two coefficients to be opposite; connectivity of the punctured bipartite grid forces every nonzero dependence to use all twelve blocks. This does not construct an equality layout.

The first new split with a five-block side is **5+8**. At that boundary equality forces six light transversal blocks, paired at three points of every row, and two always-singleton blocks. Every pair of light blocks occurs at one of the five rows, so the five rows give a one-factorization of K₆. Conversely any such factorization, with two singleton points added to each row, constructs the incidence dependence. The light coefficients necessarily have absolute weight a/2 because every pair sums to a. One exact construction uses vertex labels infinity,0,1,2,3,4 with row t pairing infinity with t and t±1, t±2 modulo 5. All five row supports have size five and all eight transverse supports have size five.

## Scope and archive transfer

The result is an adaptive erasure-pattern test, not a claim that all eleven labels are recoverable or that a Moore graph supplies or forbids the transversal. It distinguishes the generic size bound from a named failure, as in the [one-intersection peeling card](https://github.com/eliottcassidy2000/abstract-structures/blob/d07c766d74961c80b44c948a2acdf5f613a348b3/concepts/local-update-global-read/one-intersection-block-peeling.md). It also uses the same local incidence mechanism behind graph-incidence spark (see the [graph-incidence sparse recovery paper](https://mallada.ece.jhu.edu/pubs/2018-CDC-ZKVRM.pdf)), but the signs and the singleton bound here come from the uniform hypergraph columns. Neither matrix calculation gives a prime-gap or Gilbreath bound.
