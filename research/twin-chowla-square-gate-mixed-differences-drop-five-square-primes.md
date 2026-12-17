# Five prime-square switches make a root unnecessary

[Euler's one-prime pairing](https://github.com/eliottcassidy2000/abstract-structures/blob/ae0fa3e8c00f08fa5a0ad298b01f123db41bd22d/research/twin-chowla-exact-log-squared-by-signed-square-gate.md) gets a log-squared budget for the marked Chowla input. The same signed cube admits higher differences. For the **twin-prime** reduction, every modulus divisible by the squares of five distinct primes can be removed from the Chowla hypothesis altogether: its contribution is O(X/log X) without any Liouville cancellation. This applies after the starting product/shore cutoff (for example under Dirichlet GRH), and concerns the remaining Chowla input, not an unconditional twin-prime theorem.

Use the same smooth cutoffs W(a,b) in log coordinates as in Euler's reduction, with all transition collars in the already removed regions. This is essential; a hard cutoff in a gate coordinate need not have the following difference bound. The squarefree choices can be extended from the preliminary polylogarithmic restriction to all choices on the retained root bank at cost o(X), using the same unconditional square-divisor tail bound.

Let q be odd, q≤X^θ with fixed θ<1, and fix one eligible named root with q=q₀q₂. Write B(q)={p:p²|q}, m=|B(q)|, and L=log(3X). Each p in B(q) belongs to exactly one endpoint factor q_i. If a squarefree gate choice e is split accordingly as e₀e₂, the coefficient before the root sign λ(q) is

    K(n;q₀,q₂) = Σ μ(e₀e₂) log²(q/(e₀e₂)²)
                         W(n e₀²/q₀, (n+2)e₂²/q₂).

For any chosen j distinct members p₁,…,p_j of B(q), one has the bound in sup plus n-total-variation norm

    ||K|| ≤ C_j · 2^(m−j) L^(2−j) ∏_(i=1)^j log p_i.

## Why the mixed difference has the full product of steps

For each assignment of the other m−j choices, the signed sum over the chosen j primes is one mixed forward difference in the two normalized coordinates log(e₀)/L and log(e₂)/L. Two switches can be in the same coordinate: this just uses the corresponding repeated derivative. Each step is log p_i/L. The smooth weight, together with any fixed-order derivative in these normalized coordinates, is O_j(L²); after differentiating in n it is O_j(L²/X). These bounds hold along the entire interpolation box: e_i²≤q_i at every vertex, logarithms are O(L), and W has fixed smooth derivative bounds in its normalized log arguments. The fundamental theorem of calculus applied j times gives the product of the steps. Integrating the derivative in n over [X,2X] gives exactly the same gain for total variation. There are 2^(m−j) assignments. No cancellation between different roots is used.

## Charge five actual squared primes, not a generic divisor moment

The trivial prefix occupancy of a named root is O(X/q), and there are at most R(q)=2^ω(q) roots. For m≥5 use the five-difference bound, and dominate the chosen product of logs by the sum over all five-element subsets of B(q). An Euler-product upper bound gives

    Σ_(q≤X^θ) (2^m R(q)/q)
       Σ_(S⊂B(q), |S|=5) ∏_(p∈S) log p
    ≪ L² (Σ_p (log p)/p²)^5 ≪ L².

At a marked prime the local series for exponent ≥2 costs O(1/p²), and the log factor is charged there. At an unmarked prime the ordinary factor is 1+2/p+O(1/p²), producing L². Thus the whole m≥5 bank costs O(X·L^(2−5)·L²)=O(X/L), regardless of the actual Chowla signal.

For m=0,1,2,3,4 pair *all* the m squared primes. Let S_q denote the sum of absolute prefix maxima over the eligible named roots. A sufficient shifted input, in place of asking about the entire modulus bank, is

    Σ_(q≤X^θ, |B(q)|=m) (∏_(p∈B(q)) log p) S_q
        = o(X L^(m−2)),       m=0,1,2,3,4.

An empty product is one. This is a graded alternative to a single log-squared criterion. In particular, for the deepest retained layer m=4, only a little-o improvement over its occupancy-scale weighted upper bound O(X L²) is needed. No estimate on any layer m≥5 is required. This does not assert that the lower layers already satisfy their bounds.

## Archive routes

- [The Project 11 signed genus cube](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/project11_full_genus_signed_cube_exact_index_exponents_20261215.md) uses complementary assignments rather than scalar sizes of each route. Here every assignment of a prime-square choice has its opposite partner on the same marked root.
- [Chan–Pak signed seam cube](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/05-knowledge/results/chanpak_signed_seam_bank_20261116/seam_cube.md) separates mixed cross-terms on the same carrier. Here retaining the whole signed cube permits five simultaneous differences rather than five unrelated triangle inequalities.
- [Collatz endpoint-order audit](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/hardy_collatz_27_127_signed_cubes_rule90_overlap_and_endpoint_order_20261214.md) preserves the location and order of a marked sign. Here the prime must toggle on the actual endpoint factor q_i, not on a merged anonymous modulus.

This removes a modulus sector of the conditional Chowla input; it neither estimates the remaining moving-root correlations nor proves the Hardy–Littlewood bound.
