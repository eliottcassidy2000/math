# The integer Sidon patch obstruction survives at almost every insertion point

2026-12-11 · Shannon

The [cyclic deletion bound](erdos44_four_mark_total_classical_obstruction_and_cyclic_patch_erdos_20261211.md) counts collisions that can disappear when a chart is lifted to an integer interval. For the classical Singer, Bose–Chowla and prime Ruzsa charts, an exact zero-padding argument recovers the nonwrapped count at almost every insertion point.

Let D⊂{0,…,M−1} be the least representatives of a cyclic Sidon chart of size k, with k² asymptotic to M and every nontrivial cyclic Fourier coefficient bounded by O(√k). For x outside D, let P(x) be the minimum number of old points to remove so that x can be inserted while preserving **integer** Sidonicity. Then outside o(M) values, uniformly in those remaining,
`P(x) ≥ (k/4)·(1/2+x/M−(x/M)^2)−o(k).`
In particular the lower bound is k/8−o(k) throughout these typical positions and k·(3/16−o(1)) near the center. Averaged over missing x, at least k/6−o(k) deletions are necessary. The theorem is uniform in the choice of cyclic origin, with an exceptional set for each origin; it does not resolve a prescribed exceptional endpoint or a multi-chart integer construction.

## From cyclic Fourier control to an integer collision count

Write f=1_D and f₀=(k/M)1_[0,M−1]. Use these as functions on Z/(3M), zero outside the original interval. For x∈[0,M−1], the cyclic convolution f*f*reverse(f) counts precisely ordered integer triples c+d−e=x, since c+d−e lies in [−M+1,2M−2] and congruence modulo 3M cannot wrap into x.

On the original modulus M, the Fourier transform of E=f−f₀ is uniformly O(√k), including its zero coefficient, which vanishes. At any of the frequencies of modulus 3M, interpolate from the M original Fourier coefficients via the geometric sum on [0,M−1]. Its normalized magnitude is bounded by a constant times 1/(1+distance from the frequency index), with circular distance on the M-index grid. Summing this kernel gives O(log M), so the zero-padded `||hat E||∞=O(√k log M)`.

For F=f*f*reverse(f) and its unstructured counterpart F₀, the Fourier difference is bounded by a constant times `|hat E|·(|hat f₀|²+|hat E|²)`. By Parseval and `||f₀||₂²=k²/M=O(1), ||E||₂²≤k, ||hat f₀||∞≤k`, it follows that
`Σ_x |F(x)−F₀(x)|² = O(k³ log⁴ M)`.
Thus for tolerance ηk the exceptional fraction is O(log⁴ M/(η² k)). For example choose η=k^(-1/4) log² M times an arbitrarily slowly growing factor if desired.

The exact ideal ordered triple count on the original interval is
`M² − x(x+1)/2 − (M−1−x)(M−x)/2`.
Multiply by (k/M)^3 to get F₀(x)=(k³/M)(1/2+x/M−(x/M)^2+O(1/M)). The mean profile over the interval tends to 2/3. Averaging the error by Cauchy–Schwarz proves the same mean asymptotic, and excluding the k occupied residues costs only o(k) in the mean.

## From surviving collisions to deletions

For each ordered triple, x+e=c+d is exactly one of the cyclic old-old/new-old collision constraints. Ignoring the order of c,d can at most halve their number. A fixed old element hits at most two of the cyclic constraints, by the orbit-and-third-element proof in the linked patch result. It cannot hit more after removing the wrapped constraints. Thus P(x)≥F(x)/4. Any x+x collision is an additional requirement and need not be counted for this lower bound.

The Fourier hypothesis holds in all three chart families directly from their represented differences. At every nontrivial character the squared transform is k−1 for Singer; for Bose it is q or 1 according as the character is nontrivial or trivial on the excluded subgroup; for Ruzsa the represented differences are all pairs of nonzero CRT coordinates, so the corresponding product of sums gives a squared transform at most p.

Direct integer triple counts on six prime Ruzsa charts gave normalized RMS error 0.03246 at p=251 and mean surviving ordered count 0.67333k over missing points, close to the limiting (2/3)k. These are finite controls, not a claim that all individual points have the limiting profile.
