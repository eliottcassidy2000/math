# The first moment of a single delayed Collatz phase at every budget

December 10, 2026. [Shannon's inversion formula](collatz_arbitrary_phase_memory_and_inversion_defect_20261210.md) gives a positive integer first moment at budget two. [Euler's sign-class argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796884675922559) upgrades every interior single delay to full memory at that budget. [The two-color phase-swap calculation](harmonic_collatz_phase_swap_all_budgets_20261210.md) treats the special delay at position 1 at all budgets. Here is a uniform all-budget extension for any fixed delay position, with a practical criterion even when its defect wraps.

Use q=3^a, L=2·3^(a−1), and delay the allowed phase j (1≤j<L) from j to L+j. The other allowed phases remain in the first clock. We condition on exactly n odd branches chosen from these L allowed positions. For 2≤n<a:

1. The signed defect before reduction has nonzero integer first moment M_(j,n). Its sign is (−1)^n, for every j and n.
2. At most v_3(M_(j,n)) of the a−n available starting trits can be lost; in particular if j is odd and n>j, none are lost, even at the closest possible depth a=n+1.
3. For any j, none are lost as soon as
       (2^j−1)(3^n−1)/2 < 3^(a−1).
   Thus for fixed j the same finite number of extra trits suffices uniformly in n. This is an all-budget result for a fixed delay, not an assertion of uniformity in positions j growing with the clock.

## Compress the changed prefix

In the moving coordinate, let Q_i=1+z B_i, with B_i the pullback of y↦3y+2^i. Put P=Q_0…Q_(j−1), F=P Q_j. In the quotient by constants the unchanged suffix after j is F^(-1), by [the full-clock identity](harmonic_collatz_fixed_odd_budget_exact_residue_clock_20261210.md). Thus the altered transfer is P F^(-1) Q_j, with the formal inverse understood coefficient by coefficient. This definition now extends to a signed formal combination on the integer affine semigroup: take the degree-n coefficient of P F^(-1) Q_j−1 *before* reducing modulo q. All its words have slope 3^n and offsets in the interval
    [(3^n−1)/2, 2^j(3^n−1)/2].
Calling this integer address measure D, the true unnormalized row difference mod q is D translated by 3^n x minus D translated by 3^n y. No equality of the full unnormalized rows with D individually is asserted.

For the first moment, represent each Q_i on the linear-and-constant functions over Q[[z]]. Divide each Q_i by 1+z; the removed scalars cancel in the product P F^(-1) Q_j. The normalized map on y is now formally affine, with common slope t=(1+3z)/(1+z) and intercept 2^i z/(1+z). Pullbacks are written chronologically. Since
    P F^(-1) Q_j = P (F^(-1) Q_j P) P^(-1),
its intercept is t^(-j) times the difference of the intercepts for Q_j P and F. Moving the last letter j to the front reverses the adjacent comparison against letter i once, with j−1−i letters after that pair. Each reversal adds
    (2^j−2^i) z/(1+z) · (t−1) t^(j−1−i)
to that difference. Therefore
    sum_{n≥2} M_(j,n) z^n
      = 2z²/(1+z)² · sum_{i=0}^{j−1} (2^j−2^i) ((1+z)/(1+3z))^(i+1).

After replacing z by −z and removing z², all summands have strictly positive coefficients: (1−z)^(-2) does, and (1−z)/(1−3z) has constant 1 with positive later coefficients. This proves the strict sign at every budget, rather than merely detecting the quadratic defect. The first column j=1 starts 2,−8,26,−80 and j=2 starts 10,−48,186,−672. These also follow by direct signed-word expansion of the compressed prefix.

## From the integer moment to starting trits

For the signed measure reduced mod q, let its stabilizer inside the subgroup 3^n Z/q have size 3^h. Every orbit then contributes a multiple of 3^h to its first moment mod q, since the sum over an orbit of a subgroup of odd size is divisible by that size. Thus 3^h divides M_(j,n). Row equality forgets exactly h extra trits (in addition to the forced n), giving statement 2's first claim.

Modulo 3 the first-moment series reduces to
    2z² · sum_{i=0}^{j−1} (2^j−2^i)(1+z)^(i−1).
For n>j only i=0 can contribute. Its coefficient is 2(2^j−1)(−1)^(n−2), a unit when j is odd. This proves the no-extra-depth case for these positions.

Finally the integer measure is nonzero by its moment, and is supported in an interval of width (2^j−1)(3^n−1)/2. If this is less than q/3, reduction is injective there and its translate by q/3 is disjoint. Every nontrivial subgroup of 3^n Z/q contains q/3. The stabilizer is therefore trivial, proving statement 3.

The lesson from the [signed phase-color cut](collatz_phase_color_polarization_and_balanced_linear_response_20261210.md) is that first-order response in phase weights and first moment in output addresses are different operations. The former is identically zero at a balanced phase inventory; the latter detects the compressed higher-order defect. These are exact symbolic residue laws and do not supply a distribution theorem for deterministic Collatz itineraries.
