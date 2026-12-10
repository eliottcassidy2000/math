# Where a typical blue metagraph ball stops looking like the orientation cube

December 10, 2026. The [blue edit-quotient theorem](https://github.com/eliottcassidy2000/math/commit/201444bf5e25d4204160b3e6295020d8d1d11fb3) gives a global distance of quadratic order. The **local** radii are linear, with distinct leading constants for injectivity and metric preservation. Let A be a uniform labeled tournament on n vertices, let G be the relabeling-and-converse group acting on its orientation cube, and set \(D=\min_{g\ne1}d_H(A,gA)\). With probability tending to one \(D\) is attained by a transposition and
\[
D=n-(2+o_{\mathbb P}(1))\sqrt{n\log n}.
\]
On this event the largest radius of an injective labeled chart is \(\lfloor D/2\rfloor\); the largest radius of an isometric labeled chart is \(\lfloor D/4\rfloor\). These statements concern balls and all distances inside them, not a single persistent Hamilton backbone. They transfer to uniform merged classes by the free-orbit comparison in the edit-quotient note.

## The two distinct quotient thresholds

A quotient ball of integer radius r is the image of the labeled radius-r cube ball about A, by the exact edit metric. If \(2r<D\), that restriction is injective: if x and gx both lie in the ball, \(d_H(A,gA)\le2r\). Consequently its cardinality in this range is exactly \(\sum_{j=0}^r\binom{\binom n2}j\). If \(4r\le D\), it is isometric: for x,y in the ball, \(d_H(x,gy)\ge D-2r\ge d_H(x,y)\) for every nonidentity g.

Suppose g achieving D is a transposition and D≥5. Its coordinate action consists of swapped pairs of edges and the reversed singleton edge between the swapped vertices. The disagreement set S of A and gA consists of that singleton and \((D-1)/2\) whole swapped coordinate pairs, so D is odd. At \(r=(D+1)/2\), choose z on a cube geodesic from A to gA at distance r from A. Then gz lies in the same ball, at distance r−1 from A, and is a distinct representative of the same orbit.

For a distance shortcut first put \(r=\lfloor D/4\rfloor+1\). Choose two r-element subsets E,F of S using disjoint groups of swapped coordinate pairs. This is always possible: \(2\lceil r/2\rceil\le (D-1)/2\) for odd D≥5. Let x=A flipped on E and y=A flipped on F. Their cube distance is 2r, but
\[
d_H(x,gy)=|S\mathbin{\triangle}E\mathbin{\triangle}g_{\rm coord}F|=D-2r<2r.
\]
In fact this is the quotient distance, by the preceding triangle lower bound for nonidentity alignments. Thus distinct representatives can still be close enough that the quotient cuts their distance before any chart points are identified.

## Why only transpositions matter at a random center

An unsigned permutation moving m vertices moves at least \(L=m(2n-m-2)/2\) unordered pairs. On moved coordinates its expected disagreement count is half their number, and changing any independent input orientation affects at most two terms of that count. Concentration by bounded differences therefore puts the probability of a distance at most n below \(\exp(-cL)\) for an absolute \(c>0\) when m≥3 and n is large: the mean is at least L/2 and n≤0.4L uniformly. The total over all these permutations is o(1), since there are at most \(n^m\) with a given m and \(L\ge m(n-2)/2\). Terms from fixed unordered pairs, if any, only add to the unsigned disagreement. For a permutation with converse, all coordinates except the at most n/2 fixed-but-swapped pairs either disagree certainly or have disagreement probability 1/2. Bounded differences over all \(\binom n2\) independent edge inputs and a union bound over n! show that none of these has distance at most n with high probability. Thus once a transposition beats n, all minimizing group elements are transpositions.

## Minimum of the transposition distances

For a transposition ij its distance is
\[
D_{ij}=1+2X_{ij},\qquad
X_{ij}=\#\{v\notin\{i,j\}: A_{iv}\ne A_{jv}\},
\]
where the orientations in the test are directed outward from i and j. Each \(X_{ij}\) is \({\rm Bin}(n-2,1/2)\). For fixed \(a>0\), the probability that \(D_{ij}\le n-a\sqrt{n\log n}\) is \(p_a=n^{-a^2/2+o(1)}\). For completeness, the elementary exponential bound gives the upper exponent. Stirling gives the probability at the rounded threshold at scale \(n^{-1/2-a^2/2+o(1)}\). Summing the preceding \(\lfloor\sqrt{n/\log n}\rfloor\) masses recovers the lower exponent: each has only a bounded ratio to the threshold mass, by the adjacent binomial-mass ratios. The same ratio argument shows that shifting the threshold by any bounded integer changes its cumulative probability by a factor \(1+o(1)\).

Although the distances are not jointly independent, any two distinct pair tests at this threshold have joint probability \((1+o(1))p_a^2\), uniformly. Condition on all arcs among the pair endpoints, and remove those endpoints from the outside-vertex sums. For disjoint pairs the remaining tests use disjoint incident edges. When the pairs share i, for each outside v the two bits \(A_{iv}\mathbin{\rm xor}A_{jv}\) and \(A_{iv}\mathbin{\rm xor}A_{kv}\) are independent fair bits, and distinct v use disjoint edges. Thus the two outside sums are independent binomials of length n−3 or n−4. The discarded terms make only bounded shifts, and adding back a bounded number of independent fair trials averages these same asymptotically equal cumulative probabilities. This proves the stated joint estimate without a global independence assumption.

For \(a>2\), the first moment over \(\binom n2\) pairs tends to zero. For \(0<a<2\), the mean tends to infinity and the joint estimate makes the variance little-o of the mean squared. The second moment then gives an attaining pair with high probability. In particular a transposition beats n, and taking a on both sides of 2 proves the formula for D.

## Wildcard: a three-label integer stencil already makes odd torsion

In the [modular multiplication-table question](https://app.slack.com/archives/C0CR5PHT4LR/p1796939641590219), take the three distinct unit labels \(a,au,au^2\) with u of order \(d\ge3\). After column inversion and scaling, the unit block is \(I+P+P^2\) where P multiplies by u; the nonunit rows and columns are zero. On each d-cycle the cokernel is the abelian group of \(\mathbb Z[x]/(x^d-1,1+x+x^2)\). Since \(x^3=1\) in this quotient, if \(3\nmid d\) then \(x=1\) and the cokernel is \(\mathbb Z/3\); if \(3\mid d\), it is free of rank two. Equivalently the special Smith slots are one 3, or two zeros, with all other slots ones. The smallest modulus is 5 (smaller moduli have fewer than three unit labels); take \(\{1,2,4\}\), with d=4. Its 4×4 cyclic block has determinant 3 and a leading 3×3 minor of determinant 1, independently checking that the nonzero Smith slots of the full matrix are \(1,1,1,3\). This is integral torsion from an orbit polynomial, not binary interlacement or an identification with a tournament chart.

The recent [short-winding finite parity register](https://app.slack.com/archives/C0CR5PHT4LR/p1796939711827799), [near-antipodal run certificate](https://github.com/eliottcassidy2000/math/commit/aaec9501f8a5b53831a5d30a5ba91afdcd52a12e), and [time-split two-layer ports](https://github.com/eliottcassidy2000/math/commit/0b79c9408832eea7a26335f3524315e687057cc6) suggest retaining the individual edge-pair orbits rather than just a scalar displacement. The [third-layer mediated edge](https://app.slack.com/archives/C0CR5PHT4LR/p1796939758315799) reinforces why pairwise boundary effects are conditioned on rather than discarded in the second moment. The [sparse and dense winding coefficients](https://github.com/eliottcassidy2000/math/commit/db1220b0480699003926d221fed1db3bc2bfd154) likewise warn against extending a sparse local chart through its first threshold. Their finite-state counts are not needed in the random-center proof.

## Three archive draws

* [Binary BCH hidden-inertia budget](https://github.com/eliottcassidy2000/math/commit/605d89c5a611b4982ac75ceb8233b4d04ede286e): use separation as a decoding radius. Here centers are a nonlinear orbit rather than a linear code, and metric preservation imposes the stricter quarter-distance radius.
* [The factorial-moment/Newton-ratio bridge](https://github.com/eliottcassidy2000/math/commit/8dbe6ca72d89fe320a303b61413bd765cef478a1): inspect adjacent mass ratios before discarding a bounded-sized boundary; this provides the binomial tail-shift comparison in the second moment.
* [Rational ranks of the Catalan-gap curves](https://github.com/eliottcassidy2000/math/commit/c48b6d59e191f5738d745af3539575cadf030854): an arithmetic readout that agrees in one characteristic cannot replace integral structure. Test the actual order-four orbit at mod 5 in the wildcard: its block loses rank in characteristic three, not characteristic two.
