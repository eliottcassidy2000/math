# The opposite endpoint of odd-cycle missing-edge stability

**Proved.** Fix odd m≥7. For marked C_m-homomorphic graphs with edge bipartization at least bN², the sharp missing-edge fraction relative to the marked complete blow-up satisfies, with N→∞ first and then b↓0,
```
M_m(b) = 1/4 − (1/2)√((m−5)(m−3)) √b + o_m(√b).
```
Every extremizing configuration of fiber masses concentrates on an edge with equal masses in the limit. In particular a nondegenerate three-vertex star, though optimal at b=0, is excluded in the limit of positive thresholds. This is the *opposite* endpoint from [Hardy's exact near-balanced branch](https://github.com/eliottcassidy2000/math/commit/f1bdd8369c3beb26f75b91bd54c0f37dc3160841). It concerns the marked odd-cycle-homomorphic subclass of [Conjectures.io #23](https://conjectures.io/problems/erdos23-erdos-23), not arbitrary triangle-free graphs.

## Reduction and the path certificate

Let Q(x)=Σ x_i x_(i+1), with x_i≥0, Σx_i=1, and all adjacent products at least b. The graph envelope is the maximum of Q(x)−mb. A cut may leave exactly one adjacent pair uncut, giving the bound from the pair capacities. Conversely put equal edge mass b on every adjacent pair in the weighted construction. The cut count is separately affine in each split fiber, so a corner minimizes and its value is b. A vanishing blend toward the balanced mass vector (log-concavity of each product), then independent edges with a small positive mass margin, gives the same envelope in simple graphs in the limit. This is the same realization principle as the near-balanced result.

Set t=√b and j=(m−5)/2, so an odd path on m−4 vertices has 2j+1 vertices. The minimum sum on that path when consecutive positive entries have product at least one is 2√(j(j+1)). Give the i-th vertex on the smaller side, for i=1,…,j, weights (j+1−i)/(j(j+1)) and i/(j(j+1)) to its two edges. These weights have uniform marginals on both sides, totaling one. Taking weighted logs of the edge inequalities gives: the product of the two side geometric means is at least one. AM–GM then yields the claimed sum. Equality holds exactly at alternating values √(j/(j+1)) on the larger side and its reciprocal on the smaller side: equality in the two side AM–GM inequalities and the final optimally weighted sum forces these constants.

## Attain the coefficient

Choose adjacent large fibers, and put the alternating minimizing path scaled by t on the m−4 sites outside the large fibers and their two immediate outer neighbors. Put each of the two remaining outer neighbors equal to t divided by its scaled-path endpoint *in units of t*, so the outer links to the path have product b. Distribute the remaining mass between the large fibers so the two sides of the four-site central path have equal total mass. Each large fiber tends to 1/2, hence all central adjacent products are feasible for small t. If R is the remote-path mass, then R=2√(j(j+1))t. The central capacity is (1−R)²/4 minus its missing corner product, which is O_m(t²). All other capacity terms are O_m(t²). This supplies Q=1/4−√(j(j+1))t+O_m(t²), and mb is of lower order.

## No better limiting profile

The unrestricted simplex maximum of Q at b=0 is 1/4: move mass along any nonadjacent pair in the direction of no decrease (the objective is linear there), repeating until its positive support is a clique. The cycle has no clique larger than an edge. To characterize all equality points, take an adjacent pair with both entries positive. Each of the two gradients equals 2Q=1/2, and the two disjoint neighbor sets total mass one. Thus all mass is on the four-site chain centered on the edge. On that chain Q is the product of its side masses minus the outer missing corner. Equality therefore forces at least one outer entry zero, and both side masses 1/2. The limit is either an edge or a genuine three-site star.

For any sequence of optimizers at b↓0, take a convergent subsequence. The construction gives deficiency 1/4−Q=O_m(t), so the limit has equality as above.

* **Edge limit.** The two central fibers tend to 1/2 and their outer neighbors tend to zero. If R is mass outside these four sites, the central capacity is at most (1−R)²/4, remote internal capacity O(R²), and boundary capacity o(1)R. Hence 1/4−Q≥(1/2−o(1))R. The remote path forces R≥2√(j(j+1))t by the path certificate.
* **Star limit.** Let its two leaves tend to α,β>0 with α+β=1/2, and let the outside path have masses y_1,…,y_L, L=m−3 and sum R. The star contributes at most (1−R)²/4 and its two boundary links contribute (α+o(1))y_1+(β+o(1))y_L, with O(R²) remote internal capacity. Therefore the deficiency is at least
```
β y_1 + α y_L + (1/2) Σ_(1<i<L) y_i − o(R).
```
Positive limiting coefficients first imply R=O_m(t) along this subsequence (the implicit constant may depend on the limiting star). The displayed linear form is the weighted average, with weights 2α and 2β, of the two half-sums after dropping either end. Both retained paths have 2j+1 sites, so each half-sum is ≥√(j(j+1))t. In fact the coefficient is strictly larger for a genuine star: if equality held in the limit, pass to a subsequence of the bounded vector y/t. Both retained paths would have to equal the unique alternating optimum, but they are offset by one and give opposite prescribed values at each shared site. This contradiction excludes every genuine star limit for extremizers.

Together the two cases establish the sharp leading endpoint asymptotic and limiting edge concentration. At m=7 the coefficient of √b is √2; at m=9 it is √6. The proof intentionally excludes the pentagon, where the path has just one vertex and its square-root coefficient vanishes.

Arithmetic replay: 62,750 integer checks of the uniform-marginal path weights and 500 numerical checks of the feasible lower construction, for odd m from 7 through 505. The proof, including the strict star exclusion, does not rely on extrapolating these checks.

**Next test.** Determine the b-order term and compare this edge-concentrating branch with the analytic branch from the other endpoint. The present result does not establish whether the same maximizer branch persists across the full range.
