# The winning strip infimum is attained at a finite row height

A [certified 215-row profile](./absolute-shtuka-projective-215-row-half-disk-witness.md) has energy strictly below the continuum half-disk. Combining that strict inequality with the [tight-chart strip reduction](./absolute-shtuka-projective-global-compactness-cusp-reduction.md) gives more than an infimum over wider and wider strips: **some finite strip actually attains the unrestricted asymptotic coefficient**. Every saturated strip minimizer has finitely many active rows, in an initial consecutive segment, and its positive interval widths decrease strictly. This neither computes the optimal height nor identifies the minimizing masses.

## Existence of an optimal row law

Let e_* be the infimum over finite strip profiles with slope density caps φ(j) and pair kernel log(jk|t−s|), and let e_disk be the half-disk coefficient. Finite saturated strip profiles can be approximated by primitive frames, so the limsup of the discrete minimum is at most e_*. Choose a subsequence of minimizing frames realizing the liminf. The determinant-one normalization makes their empirical laws tight and controls the negative logarithmic tails uniformly. Because e_*<e_disk, the vanishing-lattice-mesh case of the compactness theorem is impossible along this subsequence. A further subsequence has positive row spacing, and the normalized slope law is an admissible countable family of rows. By the negative-tail estimate and truncation above, its determinant energy is at most the discrete liminf.

Truncating a row law to its first J rows, retaining mass m→1, and then normalizing and expanding the slope axis by 1/m restores every density cap and adds just −log m to the normalized pair energy. The integrable negative tail and monotone convergence of the positive part justify passage to the limit. The limit row law therefore has energy at least e_*; all inequalities are equalities. It is a genuine minimizing law, not a family of ever-wider approximations only. This also shows that the discrete coefficient converges to e_*.

## Its row and slope logarithmic moments are finite

Write α_j for the row masses. Choose one occupied row j₀ and two disjoint compact intervals of slopes carrying positive mass in that row, with positive separation. For every slope t, it has distance at least some fixed c>0 from at least one of these intervals. The positive determinant energy from a point in row j against that part of row j₀ is therefore at least a fixed positive mass times log⁺(c j j₀). Since the full positive determinant energy is finite, this proves
```
Σ_j α_j log j < ∞.
```
The same comparison for |t| large shows that the positive slope-log moment is finite. The slope-distance log kernel has integrable absolute value because log|t−s| differs from the determinant log by log j+log k, now integrable. Finally the entropy of the row masses is finite: comparison to probability weights proportional to j^(−2) gives
```
Σ_j α_j log(1/α_j) ≤ log ζ(2) + 2 Σ_j α_j log j.
```

## Saturate, then rule out infinitely many active rows

Apply the [fixed-strip rearrangement](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md) pairwise to the countable minimizing law, preserving α_j. Each row can be replaced by its saturated interval centered at zero. The row self and cross comparisons sum legitimately: for the original law the slope energy is absolutely integrable as above; for the new law all slopes lie in [−1/2,1/2], and its potential at zero is the finite number
```
U(0)=Σ_j α_j [log(α_j/(2φ(j)))−1].
```
Finiteness follows from the entropy and log-row moment bounds, using φ(j)≤j. The potential of each centered interval is increasing with |x|, so U(0) bounds the new slope energy below. Thus saturation keeps a minimizing law.

Varying mass between two finite occupied rows, while retaining the other centered intervals, gives the [mass derivative](./absolute-shtuka-projective-strip-activation-metastability.md)
```
2(log j + U(α_j/(2φ(j)))).
```
The formula is valid for this countable mixture: on bounded x each row potential is bounded below by its value at zero and above by a constant times its mass, so the series converges continuously by the summability just established. All active derivatives equal one finite value 2λ. But each is at least 2(log j+U(0)), which tends to infinity. Only finitely many rows can be active. The same derivative test at zero forbids skipping a lower row, and strict radial monotonicity of U forces decreasing positive widths.

Thus some finite H attains the entire asymptotic optimum, and all larger allowed widths reproduce that optimal value. The proof does not give an effective universal bound for H across minimizers. It separates that remaining quantitative problem from the already resolved possibility of an infimum reached only by escaping to infinitely many row labels.

The [wide explicit strip approximants](./absolute-shtuka-projective-strip-quantitative-disk-profile.md) approach the disk value but do not minimize the now-known strictly lower strip infimum. The [all-width entropy floor](./absolute-shtuka-projective-strip-totient-entropy-global-lower.md) still gives the current universal lower comparison. The [marked quotient chain](./absolute-shtuka-affine-repair-entire-quotient-flag-moments.md) is an independent example where retaining the whole labelled limiting object resolves a question that stage-size data alone cannot.
