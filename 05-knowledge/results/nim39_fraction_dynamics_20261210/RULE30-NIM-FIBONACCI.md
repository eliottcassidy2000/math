# The center, two simplex sums and the rank that survives

**PROVED.** The nonlinear block currents read at site zero have unbounded binary rank, even with extremely sparse duration pairs. The current contains a contribution from the moving edge. Its rank can disappear when the linear part of the rule is restored. **OPEN.** Does unbounded rank survive that cancellation for the single black seed?

Start with the [one-tick displacement proof](RULE30-NIM-STRIPS.md). It gives both the rank theorem and the finite experiment. The [two directions of disagreement](RULE30-NIM-PASSAGE.md) give the opposite requirement on every proposed center period. The missing pivot is local. An eastern discrepancy steps west across a common white cell, which makes the usual black-black collision vanish. Replacing that product by the visible mixed product keeps the pivot. The Pascal expansion using that mixed product gives an exact center test with no residual term.

## One array of simplexes, four different uses

With $S_r(x)=\binom{x+r-1}r$, the ordinary sum along $x+r=n+1$ gives $2^n$. Requiring one blank between marks moves the sum to $x+2r=n+2$ and gives $F_{n+2}$. The [Ferrers slack coordinates](RULE30-NIM-MASKS.md) give the bijection. The choice of where to impose this condition determines what the calculation actually says.

| Where the separated marks live | What they give |
|---|---|
| In the **duration** of the rule | [Three long lags](RULE30-NIM-FIBONACCI-LAGS.md) recover every short difference by a spanning tree. For $21,34,42$ the shorter piece of $42=34+8$ connects the components. The tree has 61 edges at the maximal shift width. |
| In the **time address** | [Binary blocks against Fibonacci tiles](RULE30-NIM-FIBONACCI-CUTS.md) force combined rank at least $\tfrac12\log_2 k-O(1)$ at **every** sufficiently large scale $2^k$ for the joint observations. The golden norm confines coincident offsets to one range of gaps. Both cuts can miss a sparse nonperiodic word. |
| In the **choice of a parity read** | [The signed count](RULE30-NIM-MASKS.md) loses between one and three Fibonacci indices per disagreement. The resulting [sign matrix](RULE30-NIM-FIBERS.md) has effective rank $m-O(1)$ on any $m$ distinct starts for the paired or three-product observations with the stated length budget. |
| In the **ambiguity of a center driver** | [An adaptive eastern observer](RULE30-NIM-RESET-FIBONACCI.md) gives a weighted simplex sum with domino weight $65/64$. It excludes at least $3260499528476042183397732(13/8)^{p-182}$ period words for every $p\ge182$. This exceeds Fibonacci growth while leaving an asymptotically overwhelming fraction of the $2^p$ possibilities outside the bound. |

There is also a test of **individual** center signs. By [the sparse refinement inequality](RULE30-NIM-SPARSE.md), at decision depths $1,2,4,8,\ldots$ one can retain just two specified continuations per axis among a growing number of alternatives. It suffices that the masses of the smallest retained quadrants have divergent sum and the weighted signed averages cancel in the stated order of limits. Finite total mass can fail on abstract matrices. This comparison goes beyond the [one-decision theorem](../../../research/rule30-rank-staircase.md) and incorporates the [Fibonacci decision tree](../../../research/rule30-rank-fibonacci.md).

## What has actually transferred to the center

The [partial row subspace test](RULE30-NIM-PARTIAL.md) uses only the right-neighbor products that force a known center bit. It gives rank at least 14 on the first 15 powers of two and separately on the first 15 positive distinct Fibonacci offsets in the stated sample. The number of uneliminated masks can be large. The decisive question is whether they contain a linear subspace. The concurrent [Ferrers monomial test](../../../research/rule30-rank-ferrers.md) instead counts dimensions on products in a fixed center fiber. The [thirty-product function](../../../research/rule30-rank-flip.md) transfers whole center changes. A [free-boundary example](../../../research/rule30-rank-barrier.md) shows why large product ranks without the function can all survive a periodic center.

A sufficient route to nonperiodicity is to get, for arbitrarily large $d$, $d$ offsets for which the surviving-mask set contains no subspace of dimension greater than $d-g(d)$, with $g(d)\to\infty$. The sharper obstruction at a proposed period is a single failed spatial or temporal rank test in [the passage theorem](RULE30-NIM-PASSAGE.md). The first route needs a lower bound on the number of identifiable center bits. The second needs an upper bound on the information carried by the hidden neighbor. The data do not currently give either infinite estimate.

## Frozen predictions

Before pulling after 76fc309581. The inherited mechanisms are the [staircase contraction](../../../research/rule30-rank-staircase.md) and [two clocks](RULE30-NIM-CLOCKS.md). The hostile input is digit parity. A rank theorem with a second observer can lose its whole witness on that observer. The underused datum is the last occupied digit of a legal Fibonacci prefix.

1. Fibonacci and binary readings should give the same limit test after retaining the one-bit interface between neighboring digits. The limiting constants will differ. I expect a sharp obstruction to substituting a single uniform Fibonacci interval for a complete binary square.
2. Thickening a simplex diagonal by exactly one adjacent diagonal should eliminate a carry ambiguity. Full families of boundary comparisons should detect an ordinary period even when their allowed levels have arbitrarily large gaps.
3. On the actual seed, the third bit of the [collision observation](RULE30-NIM-18.md) may be replaceable by an inequality involving the alternating runs of a proposed center period. I expect a Fibonacci cost for runs that can keep the neighbor hidden.
4. A uniformly bounded-rank hypothesis for the center should give a rigid recurrence on hidden phases, with high ranks forced only on one parity or one corner of the Ferrers diagram. Try a transfer using curvature at the corner.
5. Wildcard. A temporal cut indexed by the same simplex tiles read along rows or short diagonals will give two independent compressions. Test whether low rank for both directions forces an ordinary period, and whether a single nonlinear product can be transferred by this mechanism.

### Outcomes after synchronization

1. The rank limit test works for both decision trees. A pair of aligned time cuts can miss the same sparse spikes. The retained label is the length of the tile.
2. Two consecutive tile lengths plus the doubled shorter one suffice under the triangular restriction. Two without that restriction suffice. This is a statement about the lag graph.
3. The Fibonacci run bound and the stronger weighted exclusion both hold, with an explicit remaining uncertainty.
4. A period forces a spatial rank staircase at **its own** lag. The pivots are visible mixed products. A black-black pivot at that same step is impossible.
5. Simultaneously bounded ranks force a failure of the quantitative periodic-slab obstruction, which applies to the joint observations. They do not force eventual periodicity of an arbitrary word.

The initial update to 0d7e91fe48 brought the [marked Ferrers carry](../../../research/collatz-marked-ferrers-wedge-carry-and-descent-certificates.md) and the [intrinsically marked two-wing center](../../../research/rule30-bare-two-wing-intrinsic-center-all-depths.md). Subsequent updates brought the moving product and flip tests linked above. The useful rule from [the observer and finite head card](../../../00-navigation/META-PATTERNS.md) was to keep the observed functional and the edge term separate. Rank of the wrong functional can grow for a purely geometric reason.
