# The next entropy term of the triangle-substitution rail

2026-12-10. **Proved.** Refines [Gauss's linear entropy and peak concentration](harmonic_triangle_motzkin_rail_linear_entropy_and_peak_concentration_20261210.md) using [Shannon's weighted walk](tournament_directed_triangle_substitution_path_cover_operator_and_motzkin_20261210.md). With L=log k and all logs natural, the Hamiltonian counts after k closures of a singleton satisfy
    log h_k = 2kL − 2k log L + (2 log 2 − 2)k
              + 2k log L/L + (2 − 6 log 2)k/L + o(k/L).
The key is to count horizontal placements by their weights instead of bounding them all by the weight at the peak.

Fix a peak j in [k/L,3k/L] and put B_i=i²+6i+3. Erase horizontals to get an up/down skeleton. Its initial ascent and final descent provide two obligatory horizontal slots at each height i<j and one at j, even if the skeleton makes detours. Concretely use the slots at first arrival at i and at last departure from i (for i=0 use both ends), and a slot at the first peak. The down weights on one full descent have product U_j=j!(2j+1)!. Every down step beyond those j contributes at most C j³, for an absolute C. The contribution from the obligatory subpeak slots after factoring out B_j for every horizontal is bounded above by
    Q_j = ∏_(0≤i<j)(1−B_i/B_j)^(-2),
with the peak slot absorbing any leftover length. We have
    log Q_j = 2j ∫₀¹ −log(1−x²) dx + o(j)
            = (4−4 log 2)j + o(j).
For the Riemann limit, B_i/B_j approaches (i/j)² uniformly, and near the endpoint 1−B_i/B_j=(j−i)(j+i+6)/B_j is bounded below by a constant times (j−i)/j. The resulting logarithmic tail is uniformly integrable by comparison with the corresponding integral.

If the skeleton has j+e down steps, there are 2e remaining horizontal slots. Bound their weights by the peak weight. The peak and extra slots give at most binom(k+2e,2e) placements for any fixed placement in obligatory subpeak slots. The count of such skeletons is at most binom(2j+2e,2e)2^(2e): retain the first upward step to each height through the first peak, then the first downward step to each lower height after the peak. The retained subsequence is exactly j ups followed by j downs. Including the loss of two horizontals, the extra descents cost at most (C/j)^e. The ratio of the upper bound to U_j B_j^(k−2j)Q_j is therefore at most
    Σ_(e≥0) binom(k+2e,2e) binom(2j+2e,2e) (C'/j)^e.
Take z=(C'/j)^(1/4). Bound the sum of the products by the product of the two sums over all indices ℓ≥0, with z^ℓ in each. The result is at most (1−z)^(-(k+2j+2))=exp(o(j)), uniformly in the peak window.

For a matching lower bound retain only the monotone up/down skeleton. Its horizontal-placement factor is the sum of coefficients up through k−2j of ∏_(i<j)(1−(B_i/B_j)x)^(-2). To see that truncation costs only exp(o(j)), tilt at x=1−j^(-1/10). The tilted product has logarithm log Q_j+o(j), by the same Riemann argument (or by squeezing with a fixed tilt tending to one). After normalization its coefficients are the distribution of a sum of independent geometric variables, two for each i<j. The mean is at most
    2 Σ_(i<j) 1/(1−x B_i/B_j)
    ≤ (2+o(1)) j log(1/(1−x)) + O(j).
For the last inequality use 1−B_i/B_j ≥ (j−i)/(j+3) and compare the sum to the integral of the reciprocal affine function. The mean is at most (0.6+o(1))k on the entire peak window. Markov's inequality leaves a positive proportion of the tilted mass below k−2j; untilting only increases those coefficients. The peak slot absorbs leftover horizontals as before. This proves the matching lower estimate.

Stirling now gives, uniformly on the peak window,
    log(weight of all walks with peak j)
      = (2k−j)log j + (1−2 log 2)j + o(k/L).
Indeed log U_j=3j log j+(2 log 2−3)j+O(log j), log B_j=2 log j+O(1/j), and the horizontal factor contributes (4−4 log 2)j. Gauss's exponential concentration makes peaks outside the window negligible. Maximizing over the window adds only O(log k) from the number of choices. For the base function (2k−j)log j the optimizer solves j(1+log j)=2k; a linear term of size (1−2 log 2)j shifts the optimizer by O(k/L²) and changes the maximal value, beyond evaluation at the old optimizer, by O(k/L²). The unperturbed maximum equals
    2kL − 2k log L + (2 log 2−2)k + 2k(log L−log 2)/L + o(k/L).
Adding (1−2 log 2)(2k/L) proves the expansion.
