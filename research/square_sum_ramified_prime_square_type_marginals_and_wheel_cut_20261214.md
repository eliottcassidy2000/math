# Uniform square-type marginals sharpen the physical wheel cut

Fix odd C and p an odd prime with v_p(C)=1. In the ordered physical conflict graph x²+y²−z²=2C, the y-residue 0 mod p has limiting edge mass **2/(p+1)** and each other y-residue has mass **1/(p+1)**. This holds in every fixed macroscopic Jordan region with positive radial measure. Thus the square types of either endpoint are exactly uniform over (p+1)/2 types, even when the two endpoints are highly dependent.

Consequences for the [inert-prime residue palettes](https://github.com/eliottcassidy2000/math/blob/225198bd4e3fbfdff430333b38a5d31e734dd3be/research/square_sum_all_inert_prime_residue_cuts_and_small_palettes_20261214.md):
- At p=5 and v_5(C)=1, each of the three edges of the square-type triangle carries exactly one third of the physical edge mass. Hence every nontrivial binary cut on the three types converges to 2/3, **exact for this quotient**.
- At p=11 and v_11(C)=1, some pure square-type cut crosses at least **11/15−o(1)** of the physical edges at every large cutoff, strengthening 2/3. A fixed cut of that form works at least subsequentially. This is not an upper bound on the full graph's MaxCut.

## Count one endpoint mark without assuming a joint local law

Set D=2C and r=z−x, so r(z+x)=y²−D. Every physical conflict has x,y odd and z even by reduction mod 4. For y large enough r>0. Fix y≡a mod p and choose its odd representative a_0 modulo q=2p. Write y=a_0+qw. As D has valuation one at p, v=v_p(y²−D) is identically 0 (a nonzero) or identically 1 (a zero). The divided polynomial
```
G_a(w)=((a_0+qw)²−D)/p^v
```
is integral, irreducible and primitive: its leading coefficient only has primes 2,p, its constant coefficient is odd, and at p its constant is a unit by the specified valuation. There are no roots mod 2 or p. At all moduli coprime to q, root counts are exactly those of y²−D by invertibility of q and p. Thus the same positive mean root count λ_away applies to every G_a. This is also the conditioning-by-fixed-class move in the [density-one port proof](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md).

There are precisely v+1 choices for c, the p-part of r: write r=cn, with c∈{1,p^v} (one choice at v=0) and (n,2p)=1. Divisibility now means G_a(w)≡0 mod n. Conversely any such divisor with physical x>0 gives the required integer x and z: r and (y²−D)/r are odd and their product is 3 mod 4, so their half-difference is odd and half-sum is even.

Trim first to a bounded physical window with y/M≥ε>0. In that window r/M is bounded below; since c is fixed, so is n/M, and only finitely many translates of w/n need be counted. [Hooley's normalized root theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-distribution-of-the-roots-of-polynomial-congruences/03AADC7A245CD6CEC720223D5D8162A3) applied to each fixed G_a, and the common root-count mean, give limiting incidence measure λ_away dn dw/n in the coordinates scaled by M. In the physical marked coordinates (r/M,y/M), the change r=cn, y=qw+a_0 gives λ_away dr dy/(q r); the factor c cancels exactly. Finally at fixed y the map r=√(x²+y²−D)−x has |dr/dx|=r/√(x²+y²−D), so in the limit every choice of c contributes the same λ_away dx dy/(q√(x²+y²)). Boundary approximation uses the same rectangular and finite-translate argument as the [radial law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md). Remove the trim by that unmarked law: the mass with y/M≤ε tends to zero with ε. The denominator is therefore the sum 2+(p−1)=p+1 over all y-residues; a nonzero square type contains two roots, producing the uniform type marginal.

## Use the uniform degrees, not guessed edge probabilities

At valuation one there are no loops in these two type graphs. For p=5 the three vertices have marginal 1/3. In a symmetric physical box the unordered edge fractions have incident sums 2/3 at each type; the three equations force all three edges to have weight 1/3.

At p=11 the hub is the zero square type, linked to every vertex of the rim pentagon. Uniform marginal 1/6 implies that the total spoke fraction is 1/3 and the total rim fraction is 2/3. Color the hub white, and choose three black rim vertices around the pentagon with exactly four rim edges across the cut (for example cyclic positions 1,3,5). Randomly rotate this pattern. An individual spoke crosses with probability 3/5, an individual rim edge with probability 4/5. This gives an expected cut fraction (1/3)(3/5)+(2/3)(4/5)=11/15, whether or not individual spokes or rim edges have equal limiting weights. A subclass with only five possible cuts supplies the stated deterministic guarantee at each cutoff. The argument does not assume a uniform distribution of complete marked triples and does not contradict sharper cuts using dyadic data or the full integer roots.

## Addendum: discard the inner copy, and uniformity survives every odd valuation

Suppose p|C, (2/p)=−1 and v_p(C)=2a+1 is any odd integer. On the physical edges joining *different* square types, the preceding uniform marginals are still exact. Moreover, on those edges with p|y, the normalized root y/p is uniform modulo every fixed power of p (as an endpoint marginal, not conditional on the other type).

Indeed V=v_p(y²−D)=min(2v_p(y),2a+1), which is constant in each fixed y-progression modulo a sufficiently large power of p. The preceding proof applies with q equal to twice that power and G_a divided by p^V: primitivity still holds because the constant after division is a unit at p and odd. All j=0,…,V choices r=p^j n have the same physical limiting weight per progression. If y is a unit then V=0 and its edge is automatically inter-type (no equal nonzero type can contact itself). If p|y then V≥1, and its edge is inter-type **exactly when j=0 or j=V**: at those endpoints of the exponent interval, precisely one of r and (y²−D)/r is a p-adic unit, so x is a unit. At interior j both are divisible by p, so x is in the same zero type as y. Thus the inter-type part always gives weight 2 per divisible residue and weight 1 per unit residue mod p; refining any particular residue into deeper classes divides that weight evenly. Equivalently the nonzero-type wheel weights may depend on ramification in the whole graph, but the complete inter-type degree profile does not.

For p=11, coloring solely by square type therefore crosses at least (11/15)·(1−Z)−o(1), where Z is the inner, zero-zero edge fraction, improving the same-factor lower bound 2(1−Z)/3. For p=5 the optimum among single-depth square-type cuts is exactly 2(1−Z)/3 in the limit, even though the inside graph may itself admit a better cut after rescaling. Deeper marks are a different optimization.

## Addendum: a common macroscopic sign cannot beat the type-only triangle cut

For p=5 at odd valuation, restrict to inter-type edges and color root x by σ_(x² mod 5) f(x/M), where σ is a fixed binary type cut and f is the *same* fixed piecewise-constant binary size mask for all three types. The limiting cut fraction is at most 2/3. Thus combining these two previously separate cuts by a product does not improve the triangle optimum.

To see this, each fixed symmetric macroscopic region has equal unordered masses for the three type pairs: the equal endpoint marginals apply in that region, and the loop-free triangle equations determine its three masses. The size weight f(X)f(Y) is symmetric and is a finite signed sum of such region indicators. Consequently each pair contributes the same radial weighted integral, one third of the total. Put
```
Q(f)=∫_[0,1]^2 f(X)f(Y) dX dY / sqrt(X²+Y²).
```
The [radial Gram representation](https://github.com/eliottcassidy2000/math/blob/c22461c61174c9518153cc1d59afe21e66f95370/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md) gives 0≤Q(f)≤Q(1); the upper bound is strict unless f is constant almost everywhere, by strict positivity of the kernel. If σ is constant, the cross fraction is 1/2−Q(f)/(2Q(1))≤1/2. Otherwise the average inter-type product of the three σ_iσ_j equals −1/3, and the fraction is 1/2+Q(f)/(6Q(1))≤2/3. This says nothing about choosing a *different* size mask for each type, cuts varying with M, or recovering the discarded zero-zero edges.
