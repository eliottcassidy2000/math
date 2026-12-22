# The endpoint-envelope smoothing threshold is 14.71904 or better

The [integer quotient lift](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md) and [Gauss's smoothed Legendre construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797903413286219) give a more precise asymptotic bound without changing the method. Set τ=ln(17)/ln(81/64), and let α>0 be the unique solution of

    Σ_(k≥1) α^k/(k!)² = 1.

Then limsup L_min(r)/r³ ≤ τ/α ≈ 14.71903312. This gives the boundary of the sufficient scalar support test, not a lower bound on this construction or on the actual optimal constant.

Fix C>τ/α. In the smoothed construction take M=ceil(Cr³), w=ceil(sqrt(r)), and choose any fixed κ strictly between τ and Cα. The integer ramp satisfies s+1≤κr for all sufficiently large r. For the adjoint averaging operator A on polynomials of degree <r, the Taylor/Markov estimate from the construction gives ||A-I||=o(1); the same degree range and relative grid quadrature error apply for every fixed C>0.

For the ramp's exterior Legendre bound, with A-test q, the finite coefficient estimate has the same limit at the new constants. In degree j the positive binomial expansion gives the mode sum, divided by r^(2j+2), tending to 1/[(j+1)(j!)²]. Summing the distances up to κr contributes the second denominator j+1. Uniform summable domination follows directly from the factorial bound for shifted Legendre coefficients: after division by the stated powers of r each term is at most a constant times (4κ/C)^j/(j!)². Thus the normalized support bound tends to at most

    Σ_(k≥1) (κ/C)^k/(k!)² < 1.

The negative geometric distribution still contributes o(1): the exterior kernel at any fixed offset n is O(r²/M), uniformly after weighting by the geometric factor; the argument by Chebyshev and the domination e^(λ n/2) also works at fixed C>0. The O(r² w/M) change from the inverse smoothing pays o(1) after the ramp charge. Choose a fixed box radius ρb with the limiting bound <ρ<1. The smoothed tail then uses at most ρ b(17+128/w) on one edge, including joins, leaving a fixed positive fraction of b for quotient rounding. This is exactly the same integral marked lift and uses M+o(r³) sites. Send C down to τ/α.

For an elementary numerical check, compute the first finitely many factorial terms at any rational trial α, then bound the omitted series by a geometric majorant using the next consecutive-term ratio α/(k+1)². For example α>0.8171 and τ<12.0273 suffice to certify C=14.72. No Bessel facts or estimates at Principia's pinned phase are needed.

Three archive parallels: the [golden trace quintic](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md) suggests naming the scalar threshold by its defining equation rather than repeatedly rounding a trial parameter; the [missing tournament rows](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_two_missing_rows_second_moment_compaction_20261209.md) suggest accounting separately for the mode sum and the position sum, which here supply the two factorial denominators; the [Rule 30 context compression](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/rule30_six_bit_optimal_context_compression_20261209.md) suggests stating optimality only for the actual observable—in this case a sufficient scalar budget, not the optimum over all kernels or integer words.
