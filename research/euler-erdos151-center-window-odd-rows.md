# The exact mass split is centered in a growing odd-row window

In the [weighted Ferrers local tariff](https://github.com/eliottcassidy2000/math/commit/deaa365cd09fbfa61497a5ceb949acce4b6f229d), fix odd m=k+l and k≤l, with total masses t and 1−t on the two sign shores. For each r, I,J count the two signs in a uniform r-subset. The objective to minimize is F(t)=Σ_(r=1)^m E|t I/k−(1−t)J/l|/r.

**Theorem.** The unique minimizer is t=1/2 whenever
    (l−k)^2 [π² m²+16(m−1)] < 16 m²(m−1).
In particular for every fixed c<4/π, all sufficiently large odd m and all profiles l−k≤c√m have precisely centered masses. This extends the exact balanced-profile mass theorem to a growing family of unbalanced profiles. It does not compare their objective values.

Proof. For r<m/2, pair each subset with its complement of size m−r. At t=1/2 let X=I/k−J/l. When X≠0, direct differentiation of the two terms gives combined slope (l−k)|X|/[r(m−r)], averaged over the uniformly sampled subset of size r. For X=0 the two terms have a purely symmetric slope interval, so their center slope is zero. Thus the center of the full subgradient at t=1/2 is
    C=(l−k) Σ_(r=1)^((m−1)/2) E|I/k−J/l|/[r(m−r)].
The full r=m term alone contributes symmetric radius 2/m. Hence C<2/m implies strict, unique convex optimality at 1/2.

The hypergeometric variance gives Var(I/k−J/l)=r(m−r)/(kl(m−1)), with zero mean. Cauchy–Schwarz therefore implies
    C ≤ (l−k)/sqrt(kl(m−1)) Σ_(r=1)^((m−1)/2) 1/sqrt(r(m−r))
      < π(l−k)/(2 sqrt(kl(m−1))).
The sum is strictly below the integral from 0 to m/2 since the integrand decreases there; the integral equals π/2. Substitute kl=(m²−(l−k)²)/4 and compare to 2/m. This proves the claimed explicit sufficient condition. The exact formula for C additionally certifies centered mass at profiles outside the sufficient window if their actual slope is small enough.

This complements [Hadamard's exact even Fourier solution](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf) and [Gauss's Gaussian localization](https://github.com/eliottcassidy2000/math/commit/69fb5050cfe113afe07265a02b6226af7cf16d39): the variance estimates only the one-sided slope, but the all-label atom supplies an exact subgradient radius and locks the optimum at literal equality. Archive: [Conway cyclic Spitzer read](https://github.com/eliottcassidy2000/math/commit/d10e98131fd91116b986a29c59a99ae3221035d7), [complement-invariant spectral energy](https://github.com/eliottcassidy2000/math/commit/b02ef9adb2fd39b8f3ea8e7ac7ef805321adda13), [July overlap moment LP](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c). No claim about the full odd tariff or global Erdős #151.
