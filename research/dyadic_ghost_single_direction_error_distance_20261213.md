# Error distance for dyadic shape ghosts

The [unimodular repair](https://github.com/eliottcassidy2000/math/commit/c455e5f8f933b4063fdd5c52166d04677d93aa0b) recovers unknown integer block multiplicities from noiseless marked shape counts after a rational placement bank and the two width histograms. There is a separate robustness invariant: how many singleton counts any two placement-indistinguishable masks must disagree on. For **one** rational direction this distance is exactly six for the balanced direction and seven for every unbalanced direction, on a sufficiently large exponent chart. Thus reading the full singleton chart can correct three wrong counts in the unbalanced case, but only two in the balanced case. The original placement and histogram data are assumed exact.

## General vertex lower bound

Use the physical-multiplicity ghost polynomial of Hardy's result:
\[
 H=(X-1)(Y-1)\prod_{(m,n)}
   \bigl[2^{\max(0,m-n)}X^n-2^{\max(0,n-m)}Y^m\bigr],
\]
where the pairs are distinct positive primitive rational directions. Every nonzero ambiguity is a nonzero polynomial multiple HQ. If there are k directions, the Newton polygon of H is the sum of k+2 segments with different edge directions, hence has exactly 2(k+2) vertices. For a product over the integers, its Newton polygon is the Minkowski sum: the initial forms in any direction multiply without vanishing, so the supporting heights add. Adding the polygon of Q cannot delete any edge direction of H. Every vertex of the product polygon is an occupied coefficient, so every ambiguity has at least 2(k+2) nonzero singleton differences. This does not impose a rectangle and remains valid on any finite chart where a nonzero ghost fits.

## Exactly six or seven for one direction

Let the primitive direction be (m,n), and put U=X^n and V=Y^m, with a=2^max(0,m−n), b=2^max(0,n−m). The polynomial
\[
 (U-1)(V-1)(aU-bV)
 =aU^2V-bUV^2-aU^2+bV^2+(b-a)UV+aU-bV
\]
is divisible by H. It has exactly six terms for a=b (primitive m=n=1), and seven otherwise. This realizes the distances whenever the chart contains [0,2n]×[0,2m], or a translate of that support. Splitting its positive and negative coefficients gives genuine nonnegative integer multisets: both width histograms and the area-weighted projection agree (the latter also fixes their total kept area). Taking the same inner width makes the examples genuine masked products.

To exclude a six-term unbalanced ghost, its six support points would all be vertices of a convex hexagon, by the general vertex bound. No horizontal or vertical line can contain three of its points, since three collinear support points cannot all be vertices. Both unweighted width histograms of a ghost vanish, so every occupied horizontal and vertical line contains exactly two points, with opposite coefficients. Form the simple bipartite support graph on these horizontal and vertical lines. Every vertex has degree two; with six edges the graph is a single 6-cycle. Hence all coefficients have the same magnitude.

However the Newton hexagon has an exposed edge parallel to (n,−m), inherited from H. Only its two endpoints occur on that supporting projection line, and their weights in the area-weighted projection differ: their total exponents differ by a nonzero multiple of n−m. Thus their opposite equal-magnitude coefficients cannot cancel after weighting by 2^(i+j). This contradiction excludes size six whenever m≠n.

For full singleton reads, distance d corrects up to floor((d−1)/2) adversarial wrong counts or d−1 known erasures, by disjoint error balls or by excluding an invisible nonzero difference. The primitive constructions give matching impossibility bounds on charts containing the exhibited support. The bound for a larger placement bank is a certified lower bound only; the exact support-distance and the least size of a *selected* robust singleton bank are separate questions.
