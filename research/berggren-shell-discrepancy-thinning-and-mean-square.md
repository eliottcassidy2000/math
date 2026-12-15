# Thinning the shell clock: exact boundedness and mean-square divergence

Use the [rank-one shell rotation and its twist converse](https://github.com/eliottcassidy2000/math/blob/d66efaf05af02ecaadf748b521fb2effae47b77e/research/ramanujan_berggren_rank_one_shell_rotation_bounded_discrepancy.md). The one-parent shells come from an interval I of universal irrational length β on a circle; one shell advances the angle by θ_D. Follow only every q-th shell, from any fixed residue of the shell index. Its frequency remains β. The discrepancy has the following sharper alternative.

* For D=3, write β≡k₀θ₃ mod 1 with the signed odd nonzero endpoint coefficient k₀ in the source. The thinned count is bounded, uniformly over all starting shells and lengths, **iff q divides k₀**. In particular keeping just the even-indexed or odd-indexed half destroys bounded discrepancy on the unique bounded twist.
* For every other soluble rank-one twist no thinning is bounded.
* On every unbounded branch above, the *Cesàro mean over lengths of the mean squared discrepancy over starting shells* tends to infinity. The issue is not confined to exceptional starting phases. This asserts divergence of the average second moment, not a rate or divergence for each length.

The boundedness test is β∈Z(qθ_D)+Z, applied to the thinned irrational rotation. For D=3, irrationality gives the divisibility criterion, and when it holds the telescoping proof bounds the discrepancy by |k₀/q|, with the usual endpoint convention. For D≠3 even β∈Zθ_D+Z fails by the quadratic conjugation argument, so its subgroup from thinning also fails. Sampling within any fixed shell class has the same uniform starting-angle limit by equidistribution of qθ_D.

For the mean-square assertion put α=qθ_D, g=1_I−β, and S_N(x)=∑_(j=0)^(N−1)g(x+jα). For every fixed N the average of S_N² over starting thinned shells equals its integral over x, since there are only finitely many discontinuities. Parseval gives
```
∫|S_N(x)|² dx =
Σ_(k≠0) |ĝ(k)|² sin²(πkNα)/sin²(πkα).
```
The length-Cesàro average of the numerator tends to 1/2 for each k. If the series Σ_(k≠0)|ĝ(k)|²/sin²(πkα) were finite, the quotient coefficients ĝ(k)/(exp(2πikα)−1) would define a real L² function F with F(x+α)−F(x)=g(x). Exponentiation makes exp(2πiF) a nonzero measurable eigenfunction with eigenvalue exp(−2πiβ). Fourier analysis of circle rotations then forces β∈Zα+Z, contrary to assumption. Thus the series diverges; applying the length average first to each finite partial sum proves that the entire average tends to infinity.

The conclusion concerns witness-shell counts on soluble rank-one twists, not the physical tree depth, an endpoint on the Fermat spine, or the existence of a rational point on an unpointed twist. Equidistribution here is only used at each fixed length before the length average.
