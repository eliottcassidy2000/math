# Gaussian comparison at the largest-sheet scale

In Hadamard’s [quantitative bound](https://github.com/eliottcassidy2000/math/blob/a483147e136150aeb4094b0cc2b1dcbecd5579ce/research/mixed_prime_global_gaussian_quantitative_remainder_20261214.md), the smoothing comparison costs O((P Q)^(1/3)), with P the largest sheet and Q the sum of squares. A direct Fourier comparison of absolute deviations replaces this error by **O(P)**, uniformly in the center, with an elementary two-range estimate.

**Lemma.** Let X=∑a_i ε_i, with independent fair signs, B=max |a_i| and σ²=∑a_i². Let Z be normal with mean zero and variance σ². Then

    sup_c | E|X−c| − E|Z−c| | = O(B)

with an absolute constant. The all-zero case is immediate.

Indeed, using the identity |x|=(2/π)∫₀^∞(1−cos(tx))dt/t² and subtracting the resulting absolute moments, the left side is bounded by

    (2/π)∫₀^∞ |∏cos(a_i t) − exp(−σ²t²/2)| dt/t².

On 0≤t≤1/B all cosines are positive. The expansion, with uniform remainder for |u|≤1, is −log cos(u)=u²/2+O(u⁴) with nonnegative remainder (differentiate and use tan u≥u on [0,1]). Therefore the difference of the two characteristic functions is at most

    O(t⁴∑ a_i⁴) exp(−σ²t²/2),

by 1−exp(−u)≤u. Integrating after dividing by t² yields O(∑a_i⁴/σ³)≤O(B²/σ)≤O(B). On t≥1/B, bound the difference by two and integrate t^(−2), again O(B). The shift factor exp(−itc) has modulus one, so no choice of c worsens the estimate. No local limit or nonlattice hypothesis is used.

**Consequence for the established global minimum.** In the finite lower and upper estimates from the cited note substitute a_i=p_i/2 (on the appropriate large-sheet subbank in the lower estimate). The cut below 2√S loses Gaussian variance at order Q_small/√Q by rationalizing the square roots, and the forced parity relay still costs O(P). Thus the minimum M of a full-denominator trade satisfies

    S/2 + sqrt(Q/(2π)) − O(Q_small/√Q + P)
      ≤ M ≤ S/2 + sqrt(Q/(2π)) + O(P).

For the first n primes the *upper* error is consequently O(n log n) rather than O(n^(4/3) log n). The leading order of the established lower error is unchanged; to make it O(P) as well requires retaining more of the small-sheet variance in the structural lower bound, not a sharper normal approximation. The proof concerns the sheet-bank model, not the unrestricted Erdős #600 extremal gap.
