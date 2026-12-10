# The exact-TV bit loses a factor asymptotic to 3b/2 in information

December 10, 2026. [Shannon's fixed-budget calculation](collatz_higher_budget_capacity_and_binary_threshold_not_sign_20261210.md) separates the optimal information bit from the exact-TV bit. [Euler's large-budget result](https://app.slack.com/archives/C0CR5PHT4LR/p1796885274891309) shows that the best bit asymptotically keeps all the information. The other side is sharp: the best bit among those that **preserve TV exactly** retains only an asymptotic fraction 2/(3b) of the leading information. First send depth to infinity with budget b fixed; then let b grow.

Write S_full for the weighted-square sum in Shannon's capacity coefficient and S_TV for its maximum over TV-preserving endpoint-aware binary reads. Then
    S_full = 6b + O(1),       S_TV = 4 + O(1/b).
Thus preserving TV, including all uniform one-shot list decisions, can cost a diverging factor in statistical identification.

## Diagonalize the TV constraint by words

For a defect word u, denote its split coefficients by c_r. Put W=2^b, let P be the sum of its positive coefficients, and write
    W_+ = sum_{c_r>0} binom(b,r),   W_- = sum_{c_r<0} binom(b,r).
Since the coefficient sum is zero, P also equals the absolute sum on the negative side. An exact-TV bit must separate those signs and may put zero coefficients on either side. Its optimal weighted square at the word is
    P²(1/M + 1/(W−M)),        M=min(W_+,W_-).
Indeed the function is convex in the mass of one side, so all zeros go to one side, and one chooses the smaller possible side mass. This argument is word-local because different words occupy disjoint endpoint classes mod 3^b. The same strict cancellation criterion also shows that randomized binary encoders cannot beat this optimum.

## Only two words survive the large-budget limit

Use the [word coefficient list](harmonic_collatz_phase_endpoint_blind_exact_tv_alphabet_20261210.md), with δ=w−z. The two exceptional words B A^(b−1) and A B A^(b−2) both have polynomial, up to overall sign,
    δ(w^(b−1)−z^(b−1)).
They have two same-sign pure coefficients of magnitude one, and two opposite interior coefficients at 1,b−1. Consequently M=2, P=2, and each contributes 2+O(2^(−b)).

All other words together contribute only O(1/b). In these estimates the coefficient sums P are bounded uniformly in b, since the listed formulas have a bounded number of monomials with bounded coefficients.

* With two B runs the support is four consecutive red degrees, with alternating signs. If the support lies inside [3,b−3], both sides weigh at least binom(b,3), while there are O(b²) such words. Otherwise there are O(b) such words: near the low edge the sum of the two length parameters controlling the red exponent is bounded, and near the high edge the blue counterpart is bounded. Each sign still meets [2,b−2], so both sides weigh at least binom(b,2).
* For B^i A^h with 3≤i≤b−2 the signs are opposite at i−1 and i, both in [2,b−2]. For A B^i A^h with 2≤i≤b−3 there are opposite signs at 2 and i+1 in that interval. These families contain O(b) words.
* Only a bounded number of one-B-run words remain besides the two exceptional words. Each sign in each remaining word has at least one interior index in [1,b−1]: this follows directly from δ² for AB^(b−1), from the two adjacent pairs of the U polynomial when i≥2, and from the opposite signs at 1 and 2 in the V polynomial when i≥2. Hence both side masses are at least b.

All three error contributions are O(1/b). This proves the sharp constant four. For the full read the pure columns contribute 6b−10 and the interior contributes O(1), by the word count and binomial weights in the cited full-capacity comparison.

## Operational cost in repeated observations

At every fixed b the full and grouped channels remain singleton-spike experiments with finitely many word/split types. The [Gaussian threshold proof](harmonic_collatz_phase_swap_gaussian_sampling_window_20261210.md) applies verbatim, with the null score variance now given by
    v = 2 N C(L) (1+O_b(1/L)),
where C(L) denotes the leading capacity formula for the fixed read. Indeed its variance is the sum of N times spike² divided by the background and pair normalization. This is twice the quadratic entropy term; the extra factor 1−1/m there tends to one, with m=3^(a−b). The backgrounds grow as L^(b−1), so the uniform small-log-likelihood expansion, tilted CLT and null maximum proof have the same estimates. The threshold is log m/C(L) and the Gaussian window has width sqrt(2 log m)/C(L). In the sequential large-budget limit, the best exact-TV bit thus needs asymptotically 3b/2 times the samples of either the full split or the optimal information bit. No count here concerns observation frequencies along a deterministic Collatz trajectory.
