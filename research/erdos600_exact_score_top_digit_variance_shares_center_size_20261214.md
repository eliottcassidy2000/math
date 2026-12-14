# A one-sided variance digit saves the center size in exact-score hardness

**Parsimonious.** Multicolored k-Clique reduces to exact unit-resize score on a compact lift whose eligible graph is a star forest with at most

    ceil((2k+3)/r) + 2

distinct physical sizes, for any fixed bundle length r. The description length is F_r(k)·N^O(r). Taking r=4 uses at most k+1 sizes for k≥4, and fixed smaller k can be handled directly. The new step lets the centers share a size with the highest-register leaves: a one-sided second moment makes any trade between the two occupants of that digit impossible.

This uses the [original sign-and-moment reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) and the [isolated-balance compiler](https://github.com/eliottcassidy2000/math/blob/5f7f9c54b9454ae0e55fecea90bd7a7edac4699b/research/erdos600_exact_score_radix_bundles_isolated_balance_20261214.md). The [independent k+2 reduction](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) similarly removes the reservoir sizes, but keeps the center size separate. Neither construction addresses unrestricted Erdős #600.

## The aggregate second moment is a one-sided test

Let u_j=1−x_j in {0,1,2}. Retain the two equations selecting exactly one vertex per color (total k and the base-(k+1) color digit register); retain each color's incidence count and first moment. The incidence count gives total edge deficit D=k(k−1)/2. To require exactly one edge of each color pair **before** testing second moments, use a positional register with radix D+1 instead of three. Each pair's total deficit is initially at most D from the retained counts, so this register enforces it to be one without using endpoint agreement. For k≥4 the radix is at least two. Thus there are 2k+3 bounded equations before the final moment. Bundle these by the signed residual method, at most r per bundle. Their nonnegative coefficient vectors and signed targets use g−1=ceil((2k+3)/r) registers.

Let z_c be the chosen vertex's endpoint label in color c. Retain a single sum of the original nonnegative-coefficient second-moment rows. In deficit variables the residual of this sum equals

    Σ_c [Σ_(edges e incident to c) u_e id_c(e)^2 − (k−1) z_c²]
      = Σ_c Σ_(edges e incident to c) u_e (id_c(e)−z_c)^2 ≥ 0.

The equality uses **both** the retained incidence counts and first moments. In sign variables the direction is reversed: the final linear register value is at most its signed target U_g. Equality forces every positive-deficit edge to have both endpoints at their chosen vertices. Together with one edge per pair this restores exactly the clique bijection and the known sign sum Q=M−k−D. As before, rule out M<k+D up front.

## Use the one-sided inequality to force two requirements in one digit

Let B be a large physical radix, greater than all lower-digit discrepancies in absolute value. Realize every signed register i with repeated leaves of size B^i−1 and a fixed unit page at each star edge. Denote the total ordinary leaf count by A. **Set the centers' size to B^g−1, the highest register's leaf size.** Then a helper leaf's original weighted degree is exactly B^g, while a candidate's original weighted degree is still Σ_i b_ij B^i. In the score, the coefficient of B^g is the sum of the final register and Σ_leaves y; the unit term is just the sum of center–leaf sign products. Prescribe

    B^g (U_g+A) + Σ_(i<g) B^i U_i + Σ_i U_i.

The unit discrepancy is bounded by A+Σ|U_i|. Repeated reduction modulo B forces it and the other g−1 lower digits individually to zero. Now the retained linear constraints imply that the final register is at most U_g. The leaf sum is at most A by its sign range. Their top-digit sum is U_g+A, so **both bounds must be tight**, even though the digit only reads their sum. Thus all y=+1 and the endpoint variance vanishes. Conversely those signs and any clique attain all digits, including the unit term Σ_i U_i, which sums the candidate contributions once per actual leaf.

Add precisely A+Q isolated movable sites of the common center size. Score does not see them, and balance forces them all to −1. Only page size one and the g leaf sizes occur; the center and reservoir introduce none. Every size and every physical multiplicity has the same type of bound as in the original reduction, since the global pair radix depends only on k and each bundle has fixed length.

## Boundary

A generic signed register could exceed its target and compensate for a nonmaximal leaf sum. The square-variance condition is essential: it gives an upper bound **after** checking the lower digits. If the endpoint first moments are omitted, the difference of second moments need not be nonnegative, and such sharing is unsound. This is one-sided digit sharing, not unrestricted removal of a radix place.

## Combining top sharing with a guarded units register

The [independent units-register construction](https://github.com/eliottcassidy2000/math/blob/7e3a58fd0a425702e21d6c5194eb8faf9a0462f1/research/weil_erdos600_exact_score_dyadic_alphabet_compressed_clique_20261214.md) can be combined with the one-sided top digit: **ceil((2k+3)/r)+1 sizes suffice, all powers of two**, and r=4 therefore gives at most k for k≥4. The important point is that the units register must be readable *before* the top digit forces the leaf signs, since it can be one of the hypotheses of the variance inequality.

Move one full bundle to units; write its equation C(x)=U₀ with nonnegative coefficients c_j. Use a power-of-two radix B and leaf size B^i (rather than B^i−1) for each of the remaining registers, with center size B^g for the top variance register indexed g. At candidate j attach J c_j private triangles with both additional vertices of size one. They contribute 2J C(x) at units and no eligible leaves. The ordinary stars contribute the same high digits as before. Their units contribution L(x,y) is the sum of center linear terms weighted by their ordinary leaf counts, the leaf signs, and the center–leaf sign products. Hence |L|≤3A, and when all leaves are +1 and the remaining registers are correct, L=A+2Σ_(i≥1) U_i=:L₀.

Choose J with 2J>3A+|L₀|, then B bigger than every possible unit or middle discrepancy (including the attached private triangles). At units set the target to 2J U₀+L₀. Reducing modulo B yields the exact equation 2J(C(x)−U₀)=L₀−L(x,y), so C(x)=U₀ and L=L₀ **without assuming anything about the helper signs**. The other lower digits then give the remaining clique equations prior to variance. The upper bound on the variance register and the leaf-sum bound finish the shared top digit exactly as above. Conversely a clique with all forced signs makes L=L₀. The isolated balance sites still use the existing center size. Both J and the count of private triangles are polynomial of degree O(r) in N for fixed r; B is binary-encoded. We used one unit-size symbol, one symbol per non-unit register, and no extra center symbol. Thus the reductions remove two symbols for independent reasons, and their combination remains parsimonious.
