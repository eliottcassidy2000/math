# Exact noise envelope for one unresolved adjacent pair

2026-12-12. **PROVED, for the continuous marked-part model.** [Kaczynski's fixed-mass classification](https://github.com/eliottcassidy2000/math/commit/bc5fbe33c9702d9bc936f95f8199599066918571) gives the best fixed-parameter Hölder exponents. [Riemann's real sparse-moment comparison](https://github.com/eliottcassidy2000/math/commit/619a38a5c94dfc5347ab45f1838e7279daee899b) allows variable total and arbitrary exact cuts. The high-power formula below was independently obtained in the same Slack burst in [the finite-distance modulus note](https://github.com/eliottcassidy2000/math/commit/fb6889f776bdc8e48267df9864c27a4c32bc6f5e). The extensions here are the opposite-endpoint formula for powers below two, the uniform crossover when the excess mass shrinks with noise, and a sharp two-pair transport bound. It does not infer stability when multiple pairs can cancel as in [Littlewood's integer code](https://github.com/eliottcassidy2000/math/blob/69af29673035f7b048e259db4057da1f074a8b93/05-knowledge/results/littlewood_multipartite_mixed_code_integer_minimum_support_20261212.md), or settle the fixed-book-cap problem.

## Exact finite-displacement envelope

Consider two nondecreasing lists of k weights in [0,1] with the same total T and identical coordinates except possibly the pair at positions j,j+1. This is the observation model with all proper cuts marked except the split internal to this pair. Let l=k−j−1 be the number of slots above the pair. For a prescribed maximum coordinate displacement d≥0, define

    L=max(d, [T−l+(j−1)d]/(j+1)),
    U=min(1−d, [T−l d]/(l+2)).

Such rivals exist iff L≤U (with equality of the profiles allowed at d=0). For a real sampled power p>0, p≠1, their minimum absolute signal difference is exactly

    F_p(s*,d)=|(s*+d)^p+(s*−d)^p−2(s*)^p|,
    s*=L if p≥2, and s*=U if 0<p<2, p≠1.

At p=2 either endpoint works and the signal is 2d². In particular the largest displacement at noise at most e is obtained by retaining exactly the feasible d's with F_p(s*,d)≤e; there is no unknown conditioning constant in this description.

**Proof.** The known common pair sum is 2s. Write each pair as (s−w,s+w), w≥0, with the two radii a and a+d. For their shared singleton coordinates, the first j−1 entries can each lie in [0,s−a−d], and the last l entries in [s+a+d,1]. Every intermediate total is realizable: for instance use the same interpolation parameter between the two endpoint vectors, retaining order. A feasible pair requires s≥a+d, s+a+d≤1 and

    2s+l(s+a+d) ≤ T ≤ 2s+(j−1)(s−a−d)+l.

Setting a=0 only widens these constraints. Conversely, at a=0 these inequalities are precisely s∈[L,U], and the endpoint-vector interpolation supplies a witness for each s. The once-centered sample G_s(w)=(s+w)^p+(s−w)^p is even, strictly convex for p>1 and strictly concave for p<1. Accordingly |G_s(a+d)−G_s(a)| is minimized at a=0 for fixed s,d (integrate its increasing absolute derivative). The variation with s is determined by the midpoint difference of t^(p−1): for p>1 the derivative of F_p(s,d) is p[(s+d)^(p−1)+(s−d)^(p−1)−2s^(p−1)], nonnegative for p≥2 and nonpositive for 1<p<2. For 0<p<1 the sign is reversed, and the midpoint difference is nonnegative since the negative power p−1 is convex. This also gives nonincrease. The argument at s=d uses continuity. Choose the indicated endpoint and the a=0 witness. At p=3 the resulting least signal is exactly 6Ld².

## Two unresolved pairs: quadratic cancellation costs cubic noise

Suppose instead just two adjacent pairs are unresolved, with common pair centers s<t, and everything else is fixed. Suppose the two profiles have the same quadratic sample. Let d be the maximum coordinate displacement and g=t−s. If the change of squared radius of the first unresolved pair is u, then it is −u for the second; expansion gives the exact cubic discrepancy 6g|u|. Each wider radius is at least sqrt(|u|), since its square exceeds its counterpart by |u|; and |u|≥d² since the difference of squared nonnegative radii is at least the square of their difference. Sorting in each profile alone does not force g≥the sum of the two wider radii, as those wider radii may be in different profiles. Instead, g≥sqrt(|u|) always, and this yields the **sharp universal bound 6d³**.

For sharpness take exactly four slots, common centers s and s+d, and radii (d,0) in the first profile and (0,d) in the second. Sort order holds with one touching slot in each profile; any 0≤s−d and s+2d≤1 works. Both pairs share the necessary middle cut. The squared-radius exchanges are ±d², so the cubic error is 6d³. At a prescribed g with g≥d and enough room at both boundaries this same radii construction gives exact least cubic discrepancy 6g d². In particular, even far from zero in the weights, coalescing pair centers cause a cubic loss. This failure mode is distinct from one pair shrinking toward zero. Three unresolved pairs can cancel both quadratic and cubic changes, so the bound does not extend to three.

## Sharp crossover, uniformly at the threshold

Let l≥1, p>2 and |T−l|≤1/8, and let eta=max(T−l,0). For 0<d≤1/16, L≤d+eta/(j+1), and L+d≤1/4. Also (l+2)L+l d≤(3l+4)/16≤l−1/8, so L≤U. Uniformly there, L is comparable to d+eta (constants may depend on j). From the second derivative of G_s over 0≤w≤d≤s with p>2, the term (s+w)^(p−2) is between s^(p−2) and (2s)^(p−2), and the other term is bounded by s^(p−2). Integrating twice shows

    least moment discrepancy at displacement d  ≍_(j,p)  d²(d+eta)^(p−2).

For small e this inverts to displacement comparable to min(e^(1/p), e^(1/2) eta^(-(p−2)/2)), with the second term omitted at eta=0. The two ranges meet at e of order eta^p. A protected pair arbitrarily close to the mass threshold can therefore still show the zero-boundary rate at resolutions coarser than that scale; the square-root exponent applies at sufficiently fine resolution. Outside a small neighborhood the exact L,U formula still works. Equal parts or singleton ties are allowed here, and no exact integer attainability is asserted.

**Check.** Grouping the sorted integer lists in [0,12] by common outside coordinates for k=2,…,5 compared the exact-real lower envelope at powers 2,3,4 against 3,780 grid minima indexed by k, j, total, displacement, and power: no integer minimum fell below the predicted continuous minimum. The proof, not the grid check, supplies exact real attainability.
