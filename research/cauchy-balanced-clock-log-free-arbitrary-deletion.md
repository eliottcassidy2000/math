# Removing the logarithm from arbitrary balanced-clock deletions

Let n tend to infinity through the even integers, M=binom(n,n/2). For any fixed c<1, **every complement-closed set of at most cM/n balanced states may be deleted**, with a strictly positive law on every survivor, exact pair reads, and worst proper-cut leakage still equal to the optimum 1/(n−1). In fact the sufficient radius is (1−O(n⁻¹ᐟ²))M/n. This improves the [hypergeometric row-tail guarantee of order M/(n log n)](https://github.com/eliottcassidy2000/math/blob/a9c42d73907c70df5c19c55dd1c37d72c255890e/research/weil-balanced-clock-hypergeometric-tail-deletion-guarantee.md). Combined with the independent Walsh obstruction below, the order is sharp and the leading constant is sharp along a subsequence.

## The spectral step

Use uniform measure on the balanced slice. Let P be orthogonal projection onto constants and all pair products, C the multiplication operator by the indicator of the deleted set F, and α=|F|/M. The [balanced multislice hypercontractive estimate of Filmus–O’Donnell–Wu](https://arxiv.org/abs/1809.03546), with degree 2 and q=4, gives ||g||₄≤B||g||₂ on the range of P for an absolute constant B. Therefore

    ||CPC||₂→₂ = ||CP||₂→₂² ≤ B²√α = μ.

Indeed E[1_F |g|²]≤√α ||g||₄². This estimates the restricted projector, not its unsigned row sums; high overlap entries no longer cost a logarithm.

For μ<1 form u_λ=(I−λ CPC)^−1 1_F in the deleted coordinates for 0≤λ≤1. The mass estimate, without a pointwise inverse bound, is

    E[1_F u_λ] ≤ α/(1−μ)

by Cauchy–Schwarz and the L² resolvent norm. In the convention (Pg)(s)=E_t K(s,t)g(t), the [exact two-shore kernel](https://github.com/eliottcassidy2000/math/blob/0741d70d9f11301870be04f1e27af287f95a63fb/research/artin-balanced-clock-exact-two-shore-gram-batch-guarantee.md) has K≥−n/2: its minimum is bounded below by its value with squared overlap zero. If any u_λ coordinate first hit zero, the fixed-point identity there would give

    u_λ(s) ≥ 1 − (n/2) α/(1−μ) > 0,

a contradiction for α≤c/n and large n. Thus u=u₁ is positive on F. Set the new density to 1−u+Pu. It is zero on F and at least the same strictly positive bound off F. Orthogonality preserves normalization and each pair product; complement symmetry of F and P makes odd cut reads zero.

## The proper-cut bill has leading constant one

For an even cut J of size j between 4 and n/2, let χ_J be its product of signs, and write m_j=Eχ_J. The uniform moments are m₀=1 and m_j=−(j−1)m_(j−2)/(n−j+1), as follows by multiplying the zero sum of all n signs by a product of j−1 distinct signs and taking expectations. The exact projected-cut formula from the [residual calculation](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md) is

    Pχ_J = m_j +
       [(n−1)(n−3)/(2((n−j)²−1))] m_(j−2)
       · [(Σ_(i∈J)s_i)² − j(n−j)/(n−1)].

The coefficient in square brackets is bounded absolutely by 2, uniformly for 4≤j≤n/2. For j=4,6 the centered quadratic is bounded independently of n and |m_(j−2)|=O(1/n). For j≥8 the moment is at most |m₆|=O(n⁻³) by the recurrence, while the centered quadratic has size O(n²). Consequently ||Pχ_J||∞=O(1/n) uniformly, so ||χ_J−Pχ_J||∞≤1+O(1/n).

The change in any such cut expectation is bounded by

    |E[u(χ_J−Pχ_J)]| ≤ (1+O(1/n)) α/(1−μ).

The slack before the admissible leakage cap is at least 1/(n−1)−|m₄|=(n−6)/[(n−1)(n−3)]=(1+O(1/n))/n. For α≤c/n the change is ≤(c+o(1))/n, leaving all cuts legal. More quantitatively μ=O(n⁻¹ᐟ²) for α≤1/n, giving the claimed sufficient radius with a sufficiently large absolute constant in the O term. Pair moments still attain the cap, so the resulting worst leakage is exactly 1/(n−1).

## Structural transfer

The [March transfer matrix](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) separates endpointwise rows from spectral invariants; here a restricted operator norm, not a pointwise maximum, controls inversion. [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) motivate retaining both complementary states in the deletion set. The [two-shore signed kernel](https://github.com/eliottcassidy2000/math/blob/0741d70d9f11301870be04f1e27af287f95a63fb/research/artin-balanced-clock-exact-two-shore-gram-batch-guarantee.md) controls positivity separately from inversion. None of these clock estimates establishes the arithmetic divisor location.

## Matching order and a sharp subsequence

[Riemann's independent Walsh obstruction](https://github.com/eliottcassidy2000/math/blob/91a03b2db0a2779246630fecdcb4d1f52fc0f4de/research/riemann-artin-balanced-clock-deletion-obstruction-walsh-cosets.md) closes the order gap. Take d=ceil(log₂ n) named ports and forbid the monochromatic cell on them. The d−1 star pair reads generate 2^(d−1) distinct even characters modulo the full cut; none of the nonidentity ones has modulus exceeding 1/(n−1). Fourier inversion forces that cell to have probability at least (n−2^(d−1))/(2^(d−1)(n−1))>0. The uniform slice fraction of that cell is exactly 2∏_(j=0)^(d−1)(n/2−j)/(n−j), at most 2^(1−d)≤2/n. Thus the universal deletion radius is Θ(M/n). For n=2^k+2, we have d=k+1 and the forbidden fraction is at most 2^(-k)=(1+o(1))/n. Our lower bound matches along this subsequence, so the leading coefficient 1 is sharp there and is the liminf over even n. The leading coefficient for general n remains open.
