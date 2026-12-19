# Optimal cover faces give the exact logarithmic power of joint powerful tails

Keep the fixed offsets, arbitrary hypergraph of marked windows W_j, and positive thresholds T^a_j of [the fractional-cover exponent](https://github.com/eliottcassidy2000/math/blob/a3d6ad3918810c7ada2c5713e29a56d5316459a2/research/erdos367-935-powerful-pattern-fractional-cover-exponent.md). Let τ be the minimum sum of a feasible cover u_i and let d be the dimension of its optimal face F (a point has dimension zero). Then
```
Pr(all windows exceed their thresholds) ≍ T^(−τ/2) (log T)^d.
```
The bounds have positive constants depending on the fixed pattern and the exponents. This determines the logarithmic power without asserting an exact leading constant. Examples: two equal thresholds with ℓ≥1 shared sites have F the simplex on the shared sites and d=ℓ−1; the three two-site edges on a triangle have a unique fractional cover, giving probability ≍T^−3/4 with no log factor.

## Uniform orthant bound

In the limiting independent-prime Haar law, for arbitrary x_i≥1,
```
Pr(B₂(n+i)≥x_i for all i) ≪ ∏ x_i^−1/2.
```
To verify this, remove one factor (δ₁−p^−2δ_(p²)) in each site coordinate of the local law. In the product weight ∏√x_i the resulting Euler correction converges absolutely: above the offset diameter only one site can have a nonzero valuation, the exponent-two term of weight p^−1 cancels, higher exponents have total weighted order O(p^−3/2), and products of two carrier terms are O(p^−2). Small-prime moments are finite because only one site can have unbounded valuation. Restore independent square carriers with weight a^−2 at a² per coordinate. Their one-coordinate tails are O(x_i^−1/2), also for x_i<1 when needed after translating by a correction atom. Summing the weighted absolute correction establishes the displayed bound.

## The upper bound is a tube around the optimal face

Put L=log T and bin each log B₂ by its integer part z_i. A bin that can meet all thresholds obeys the cover inequalities after adding a bounded constant to each coordinate, independent of T. By the orthant bound a bin costs O(exp(−Σz_i/2)). Count feasible bins with Σz_i in [τL+j,τL+j+1], ignoring a fixed shift of that origin.

At excess j above the minimum, each point lies within O(j+1) of LF. One elementary proof writes the cover polyhedron as the convex hull of its finitely many vertices plus its nonnegative recession cone. Each nonoptimal vertex has a fixed positive cost gap, and every nonzero recession ray has positive total coordinate cost. Replace nonoptimal vertex mass by any one optimal vertex and drop the recession part; the change is O(j+1) after scaling. Cover the bounded d-dimensional face LF by O((L+1)^d) unit balls. Its (j+1)-tube contains O((L+1)^d(j+1)^|I|) integer bins. Summing the exponentially decaying j cost proves the upper bound.

## The lower bound uses many disjoint marked square boxes

Take a compact piece inside the relative interior of F, full dimension d. Every active coordinate (not identically zero on F) is bounded away from zero there. Its L-dilate provides ≫L^d distinct integer bins: take a sufficiently separated unit-scale net and round active coordinates up. Increase by a fixed constant if necessary, so every point in each coordinate box meets all the original inequalities and every box still has total log cost τL+O(1). Coordinates identically zero on F can remain unmarked.

At each active site i require the part of B₂ supported on primes p>K to equal a_i², with a_i ranging over integers in the fixed-ratio box [exp(z_i/2),exp((z_i+1)/2)), pairwise coprime and free of primes ≤K. Choose K exceeding the offset diameter. These events for distinct marked tuples are disjoint. For each tuple their Haar probability is at least
```
c_K ∏ a_i^−2 ∏_(p|∏a_i) (1−1/p).
```
Indeed at p|a_i the prescribed even exact valuation at i has that probability and excludes all other offsets; at unused primes p>K require no square anywhere, which costs a positive convergent product. Smaller primes are free and cannot hurt an exceedance.

Here the weighted proportion of admissible tuples in every such box is bounded below uniformly. To see this, choose each a_i uniformly from its interval after removing divisibility by the fixed primorial through K. For p>K its conditional divisibility probability is O(1/p)+O_K(1/X_i), with X_i the interval scale, by counting progressions modulo the primorial. A union bound for p dividing two coordinates costs O(Σ_(p>K)1/p²)+o(1): the cross terms are O_K(log log min(X_i,X_j)/min(X_i,X_j)) and the last term is O_K(1/max(X_i,X_j)). The expected sum of 1/p over p dividing any coordinate with p>K is also O(Σ_(p>K)1/p²)+o(1). Choose K fixed and large and apply Markov to keep a fixed positive fraction with product of (1−1/p) bounded below as well as pairwise coprimality. All active X_i grow uniformly because of the chosen relative-interior piece. Each box thus contributes ≫∏exp(−z_i/2) ≍T^−τ/2. Sum its disjoint ≫L^d contributions.

This is a stationary natural-density result. The [divisor-inversion power range](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-powerful-block-local-law-power-range.md) then transfers the order to actual starts in a dyadic box whenever its total variation error is smaller than the displayed tail. Neither result is a pointwise bound on extremal blocks.


## All mixed cutoff layers

The same proof gives exact logarithmic powers for [Euler's mixed square/cube cover](https://github.com/eliottcassidy2000/math/blob/04e91de7ba9ffcad5d9129945316bf0a3c011220/research/erdos-powerful-pattern-mixed-square-cube-cover.md), and for every finite cutoff menu 2,…,r. At each site add one layer for every exact exponent m<r and one for exponents ≥r. Give layer m weight cost 1−1/m, interpreting m=r for the top layer. A B_j window constraint includes exactly the layers m≥j. Let τ_* minimize the weighted cover cost, and d_* be the dimension of the minimizing face. Then the simultaneous exceedance probability is ≍T^−τ_*(log T)^d_*.

For the orthant bound remove the carrier with mass p^−m at p^m in each named site-layer, in the norm weighted by x_m^(1−1/m). Leading atoms all have weighted size 1/p and cross terms are O(p^−2). In the top layer exponents ≥r+1 contribute O(p^−1−1/r). The independent layer carrier has mass a^−m on a^m and tail O(x^−(1−1/m)). The geometric tube argument uses a weighted sum instead of an unweighted sum and is unchanged (every nonzero recession direction still has positive cost). For the lower boxes, use squarefree a in each layer's a^m box, so its marked prime powers have exactly exponent m, even in a lower layer. Squarefreeness excludes only another O(Σ_(p>K)p^−2)+o(1) subset: in a box of scale X the extra progression-count error sums over p≤O(√X). The same pairwise coprimality test is across all active site-layer coordinates. This proves the extension without treating different exponents at the same prime as independent.

The [improved marked total variation rate](https://github.com/eliottcassidy2000/math/blob/a28d1d7973e32c73f7ce45507db6585f068917c5/research/gauss-erdos367-935-powerful-window-finite-box-two-thirds.md) yields the same order at T=X^θ provided θτ_*<1/3. For one square layer, τ_*=τ/2, so θ<2/(3τ).
