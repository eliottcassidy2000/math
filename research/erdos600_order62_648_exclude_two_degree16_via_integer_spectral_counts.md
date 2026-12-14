# Order 62: an integer eigenvalue count excludes the two-degree-16 profile

This removes one more cap-one profile from the [648 equality window](https://github.com/eliottcassidy2000/each-problem/blob/989d963eb600214f2fb3937b68e417a1d2fa1aee/erdos-600/order62-648-heavy-negative-charge-exclusions.md): a cap-one graph on 62 vertices with 648 edges cannot have **32 degree-22 vertices, 28 degree-20 vertices, and two degree-16 vertices**. The real-valued cubic test misses this case by a small positive amount even with its shift optimized. The additional observation is that an integer number of eigenvalues must occupy each of its two small wells.

## Set up the exact cubic

Use the high-neighborhood matrix of the [weighted missed-page Gram certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md): \(C=J+M/10\), where \(J\) is adjacency on the 32 high vertices and \(M\) is the symmetric missed-page matrix. Then \(C\) is entrywise nonnegative, has zero diagonal, has at most one eigenvalue larger than \(11/10\), and
\[
 \operatorname{tr}C^2\ge2(11\cdot32-216)=272,\qquad
 \operatorname{tr}C^3\ge0.
\]
Its Perron eigenvalue \(\lambda\le9\) by the separate-site Perron test. In detail, for each high vertex give weight \(1+w_i/16\), where \(w_i\) is its incident negative charge (two sites of charge 2). The bound on the sum of these weights over its high neighbors comes from each nonadjacent negative site having at most eight common high neighbors and each adjacent one at most one. This yields the bound \(\lambda\) whenever \(\lambda\ge7+32/(\lambda+7)\), here equality at 9. The missed-page row correction is allowed since the largest weight is at most \(5/4<5\).

Put \(r=4.66\) and \(P(x)=(1.1-x)(x+r)^2\). Every nonleading eigenvalue contributes nonnegatively. For their sum the cubic trace and Perron upper bound give
\[
 0\le \sum_{i\ge2}P(\lambda_i)
 \le Q(\lambda):=(1.1-2r)272+1.1r^2\cdot32+
             (\lambda-1.1)(\lambda+r)^2.
\]
This expression is increasing on the relevant range \(\lambda\ge\sqrt{272/32}\), which follows from nonnegative symmetry and the squared trace bound. Exact substitution gives \(Q(8.99)<0\) and \(Q(9)=2.65436<2.655\). Hence \(8.99<\lambda\le9\), and the total nonleading budget is less than 2.655.

## Count the roots near each well, without rounding individual eigenvalues

Split the nonleading eigenvalues at \(-1.78=(1.1-r)/2\). Say \(m\) belong to the lower well, and write them as \(-r+\delta_i\). The other \(31-m\) have form \(1.1-\epsilon_i\), with \(\epsilon_i\ge0\).

- In the lower well \(1.1-x\ge2.88\), so \(|\delta_i|<1\). It follows that \(1.1-x>4.76\) there, and consequently \(\sum_i\delta_i^2<2.655/4.76<0.56\).
- In the upper well \(|x+r|\ge2.88\), hence each \(\epsilon_i<2.655/2.88^2<0.321\). Thus \(|x+r|>5.439\) throughout the upper well, improving the collective bound to \(\sum_i\epsilon_i<2.655/5.439^2<0.1\).

Zero trace now requires
\[
 \bigl|5.76m-(\lambda+34.1)\bigr|
 \le \sqrt{0.56m}+0.1.
\]
But \(\lambda+34.1\) lies in \((43.09,43.10]\). For \(m\le7\), the left side is at least \(43.09-40.32=2.77\), whereas the right is smaller than \(2.1\). At \(m=8\) the two bounds are 2.98 and less than 2.22; for larger \(m\) the left grows by 5.76 per step and the right grows by less than 0.75. No integer \(m\) works. All decimals used in the argument are terminating rational numbers with inequality directions as displayed.

This incompatibility uses the pair \((\text{trace},\text{integer well multiplicity})\), not an improved pointwise bound on any one eigenvalue. It is a strict exclusion of the specified profile; the other 648 profiles and the unrestricted strict comparison at order 62 remain open.

Archive transfers: the [Grassmann orbit-rank probe budget](https://github.com/eliottcassidy2000/math/blob/ebf66cd0b3ff55398006606375700ba507c3322e/research/grassmann_rank_probe_sharp_budget_by_minimum_orbit_rank_20261214.md) is a related reason to retain a discrete count rather than a smooth moment score (here the count is in two spectral wells); the [divisible-stride Frobenius walk](https://github.com/eliottcassidy2000/math/blob/9b24dfa38e0133e127743fb1f854046fa2759b9f/research/projective_frobenius_coherent_walk_all_divisible_strides_and_phases.md) retains the phase after coarsening; and the [polar fiber norm plus page penalty](https://github.com/eliottcassidy2000/math/blob/a84bd466e78bc9b2a18d99d796792d13f10c2c7e/research/erdos600_polar_81_unequal_234_fiber_969_exact_optimum_20261214.md) keeps a discrete mark after a quadratic relaxation. The present exclusion is the explicit two-well calculation.
