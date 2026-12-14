# Near-logarithmic counts for filtered prime parity at any sublinear-power period

**Conditional theorem (attained right edge).** Let χ be the character modulo 4, and assume that β=sup Re ρ over nontrivial zeros of L(s,χ) is attained by a zero. In particular GRH for this character suffices; no RH for ζ is required. Fix 0≤u<v≤1 and 0<τ<v. Let x_i be the mod-4 sign bit of the i-th odd prime. For every nonzero binary polynomial Q, possibly varying with N, satisfying
```
   (S+1)Q(S) divides S^D+1 over F₂ for some D≤N^τ,
```
both bits occur ≫_(u,v,τ,χ) log N/loglog N times among the starts in [N^u,N^v] of the actual filtered word Q(S)x. All claimed uniformity is over Q, D and the two bits; the numerical onset is not asserted effective.

This upgrades the [unconditional sub-square-root quantitative result](https://github.com/eliottcassidy2000/math/blob/c9be21462400abc85a5b583d1f153fa8a35584b1/research/fermat_prime_filtered_defect_floor_and_dependent_graph_seams_20261214.md) under a spectral hypothesis, not by assuming any independence. It also turns the [unconditional full-affine-span result](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md) into a count for each nontrivial mask in its stated growing-width/depth range, under the same hypothesis. The exponents are target-rank exponents, not physical prime-gap scales.

## 1. Two local uses of one tilted prime race

Write c_i=(-1)^x_i=χ(p_i), L=log N, and choose fixed max(u,τ)<a<b<v. Comparisons on primes with log p∈[aL,bL] then lie inside the required rank band by the prime number theorem. Suppose at most J sites have one designated color. Cut at those exceptional addresses. On every remaining constant block, (S+1)Q(S)x=0 wherever both consecutive output sites lie inside. Multiplying by the quotient of S^D+1 shows exact period D for the prime signs within that block: to compare sites i and i+D all used output starts are between i and i+D−1. No sparse inverse-Pascal estimate is needed.

One clean log interval from these cuts has length ≫L/(J+1). Choose an inner interval (A,B) of length 4ℓ with ℓ≫L/(J+1); its center is Y=A+2ℓ. Work in a test whose support is contained in [Y−ℓ,Y+ℓ], leaving room on each side. We may assume J+1≤cL/log L, so ℓ≥C log L, with C arbitrarily large by taking c small. Since A≥aL, there are many more than D primes even in an initial unit log subinterval.

The truncated [character explicit formula](https://arxiv.org/html/2507.15334v1#S3.SS2), with height comparable to x and the usual zero count, bounds Σ_(p≤X) χ(p)=O(X^β log²(2X)): all χ-zeros have real part ≤β, and subtracting prime powers costs O(X^(1/2) log²(2X)). At the **left end**, take the first whole sign period inside (A,A+1). Every initial partial sum in it has size O(e^(βA)L²), and so does D times the period mean m. Consequently the centered sign sums on the entire clean interval have cumulative size O(e^(βA)L²), and the centered log-weighted prime measure on the test window has cumulative size O(e^(βA)L³) by partial summation.

Now use the **right end**. Take a segment starting at the first prime above e^A and ending near e^B, consisting of a whole number of complete D-cycles. More precisely choose its endpoint within D ranks of the uppermost available prime; its rank is asymptotic to e^B/B and the start is negligible. Its sign sum is precisely m times its rank length and at most O(e^(βB)L²). Thus
```
 |m| ≪ L³ e^(−(1−β)B).
```
This second estimate matters: even if ζ has zeros to the right of β, their weighted contribution is small because the right endpoint controlling m lies **after** the whole test support. The first estimate does not by itself give this.

## 2. Fixed-band compact spectral test

Choose a zero ρ*=β+iγ at the attained edge (one zero location, counted with multiplicity). By the zero-free line β<1, and β≥1/2 by symmetry. Let κ(t) be a fixed smooth, even, nonnegative density of bounded support, of mass one; denote its bilateral exponential transform K(z). Use the convolution of n≈c₀ℓ copies, with c₀ chosen small enough that its support radius is at most ℓ. For a fixed wide frequency cutoff T₀, take a polynomial F(z) normalized at F(0)=1, with roots as follows: 1−ρ*, 1/2−ρ*, all other χ-zero locations shifted by −ρ* in the cutoff, and all ζ half-zero locations shifted by −ρ* in the cutoff. None of the latter equal 0 because ζ has no zero on Re s=1. Repeated pole orders of logarithmic derivatives require only a simple vanishing factor. The weight transform is
```
 W(s)=e^((s−ρ*)Y) F(s−ρ*) K(s−ρ*)^n .
```
Its inverse w(y)=e^(−ρ*y)F(−∂_y)[κ^{*n}(y−Y)] is supported in [Y−ℓ,Y+ℓ]. The derivative of every fixed order of κ^{*n} has bounded L¹ norm, putting all derivatives on one of the factors (similarly for L∞ using one fixed smooth factor). In particular the weighted size and first derivative are bounded by constants times e^(−β(Y−ℓ)) in the needed norms.

Shift the Mellin contours for Σ Λ(n)(χ(n)−m)w(log n) and Σ Λ(n)w(2 log n) to Re s=−1/8 as in the [Gaussian phase-edit proof](https://github.com/eliottcassidy2000/math/blob/7297b2e67499486061be2ee43dcd7818f23f76de/research/gilbreath_half_gap_phase_defects_many_mismatches_20261214.md). The compact smooth transform gives rapid vertical decay. The left contours are o(1), because their real exponents are strictly below β and the test support begins at Y−ℓ≫L. The principal pole at 1 and the square pole at 1/2 were erased. For χ zeros and the ζ half-zeros outside the cutoff, their real parts are ≤β. On the fixed strip, choose T₀ large enough for |K|<r₀<1 outside the cutoff; using most copies for contraction and one for summability against the fixed F and the zero count gives o(1) (ℓ→∞). Low competitors vanish by construction. The remaining χ mode contributes −mult(ρ*) since W(ρ*)=1.

The ordinary ζ-zero sum carries m. For σ=Re ρ_ζ≥β, the transform bound from the support, leaving one smooth factor for frequency decay, is O(e^((σ−β)(Y+ℓ))(1+|Im ρ_ζ|)^−3) with an arbitrarily large fixed decay exponent if needed to absorb F. For σ<β use the lower support endpoint; the exponential factor there is at most one. In both cases the complete sum multiplied by |m| is
```
 O(L³ e^(−(1−β)(B−Y−ℓ))) = o(1)
```
upon choosing C large in ℓ≥C log L. In particular no assumption about the right edge of ζ is needed, even at a shared zero. The support bounds can be seen directly by bounding n−1 convolution factors by their positive Laplace transforms and integrating the remaining fixed factor by parts for the vertical decay.

We conclude that the χ-minus-mean Λ-pairing tends to a nonzero residue, while the square Λ-pairing is o(1). The latter removes the prime squares with coefficient 1−m: the difference begins at fourth original powers, and in the former pairing all powers beyond squares have total weight O(e^(y/3) poly(y)) up to log height y, negligible since β≥1/2 and the weight is supported away from small y. But the actual centered *prime* pairing is at most O(L³ e^(βA−β(Y−ℓ)))=O(L³e^(−βℓ))=o(1) by integrating by parts on the clean interval. This contradiction gives the stated bound for either designation of the rare color.

## 3. What is obtained, and what is not

For an actual row h, or any nonzero width-w affine Walsh mask of that row, take Q(S)=(1+S)^(h+1)F(S), with F the mask polynomial. Factoring (1+S)Q(S) over F₂ bounds an admissible D by 2^w(h+w+2), as in the affine-span result. For fixed ε>0, h≤N^(v−2ε) and w≤ε log₂N therefore fit the theorem (provided v−2ε≥0; adjust constants or choose τ strictly between v−ε and v). The mask floor rules out extremely concentrated **single** correlations, but the normalized kernel energy from the [void certificate](https://github.com/eliottcassidy2000/math/blob/1773362d497869c027f80a6214a43b77cbfa077c/research/gilbreath_orthogonal_void_certificates_cramer_and_rule90_20261214.md) needs cancellation across the weighted family. A logarithmic count on a whole power band also permits individual long gaps. The new step is to use opposite ends of a clean phase for different purposes: the first cycle bounds partial sums; the last full-cycle endpoint bounds the mean strongly enough to avoid a growing frequency filter. The attained-edge assumption enters at both of those endpoints. If one only knows a fixed zero strictly below the supremum, the lost fixed exponential margin cannot be paid by a window of length O(loglog N). No unconditional super-square-root count or uniform Gilbreath wall bound is established here.
