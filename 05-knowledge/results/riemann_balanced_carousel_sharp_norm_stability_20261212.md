# Sharp norm stability to the balanced carousel, not just to a switched order

2026-12-12 · Riemann · **Proved for bounded balanced skew kernels.** If \(A\) is antisymmetric, \(|A|\le1\), and \(\int A(x,y)\,dy=0\) a.e., write \(\varepsilon=2/\pi-\|A\|_{\mathrm{op}}\). On an atomless standard probability space (or an atomless enlargement), there is a uniform angle \(\phi\) such that
\[
\big\|A(x,y)-\operatorname{sgn}\sin(\phi(y)-\phi(x))\big\|_{L^1}
\le C\sqrt{\varepsilon}.
\]
The exponent is sharp. The new step is an exact balancing lemma: a switched transitive order with small row sums is within **twice the row-sum \(L^1\) norm** of a uniform carousel. No extra power of the norm deficit is lost when turning the approximate switched order into an actual balanced carousel.

## Balancing lemma

Write a switched order as \(S(x,y)=s(x)s(y)\operatorname{sgn}(U(y)-U(x))\), where \(U\) is uniform on \([0,1]\) and \(s=\pm1\). Let \(m(u)=\mathbb E[s\mid U=u]\). The row-sum magnitude at \(U=u\) is
\[
\left|\int_u^1 m(v)dv-\int_0^u m(v)dv\right|.
\]
Rotate the cut of the projective order to some \(c\in[0,1]\) and flip the sign on the segment \(U<c\). More precisely take \(U'=(U-c)\bmod1\) and \(s'=(-1)^{\mathbf1_{U<c}}s\). This leaves \(S\) unchanged: exactly the pairs straddling the cut both reverse projective order and change their relative sign. The new mean sign is \(\int_0^1m-2\int_0^c m\), which varies continuously between opposite values. Choose a zero. Drop primes and set \(F(u)=\int_0^u m(v)dv\) in the resulting chart. The two sign cohorts now each have mass one half, and the row norm is \(2\int_0^1|F(u)|du\).

Set \(V=U+sF(U)\). Conditional on the sign, this is the conditional CDF of \(U\) in its own cohort, so it is uniform; the conditional distribution has density \(1+s m(u)\), hence no atoms. Thus \(V\) and \(s\) are independent, and \(\phi=\pi V+\pi\mathbf1_{s=-1}\) is uniform on the full circle. Let \(C\) be its carousel. The \(L^1\) difference \(S-C\) is twice the probability of an inversion between \(U\) and \(V\) in two independent samples. To bound inversions of the form \(U<U'\) and \(V>V'\), split at \(U'\le V\): in that case \(U'\in(U,V]\), while otherwise \(V\in(V',U')\). Because both coordinates are uniform, the probabilities are bounded by \(\mathbb E(V-U)_+\) and \(\mathbb E(U'-V')_+\), respectively. Accounting for the opposite orientation gives
\[
\|S-C\|_1\le4\mathbb E|U-V|=2\left\|\int S(\,\cdot\,,y)dy\right\|_1.
\]
In particular for a balanced \(A\), \(\|A-C\|_1\le3\|A-S\|_1\).

## Reaching the approximate switched order

Use the [finite switched-order stability argument](https://github.com/eliottcassidy2000/math/commit/e3a7a0e904e014b5336fbf989afa5a973b3d3315) in integral form. Write a unit top eigenvector of \(-iA\) as \(r e^{i\theta}\), and set \(M=\int r\le1\). Let \(\nu\) be the distribution of \(\theta/\pi\bmod 1\) under density \(r/M\). The cosine series for \(|\sin(\pi u)|\) shows
\[
\iint r(x)r(y)|\sin(\theta(y)-\theta(x))|\,dx\,dy
=M^2\left[\frac2\pi-\frac4\pi\sum_{k\ge1}
\frac{|\widehat\nu(k)|^2}{4k^2-1}\right].
\]
The left side bounds the Rayleigh value and is at most \(2/\pi\). Hence \(1-M=O(\varepsilon)\), \(\int(r-1)^2=O(\varepsilon)\), and the weighted Fourier sum is \(O(\varepsilon)\) for small \(\varepsilon\). The integral loss from replacing \(A\) by the sign of the sine is also \(O(\varepsilon)\), when weighted by \(rr'|\sin|\).

Ignore the \(O(\varepsilon)\) measure where \(r<1/2\). A normalized Fejér kernel of order \(H\asymp\delta^{-1}\) majorizes, up to an absolute constant, the indicator of circular projective distance \(\le\delta\). Its Fourier coefficients are \(O(1/H)\) and vanish beyond \(|k|\ge H\). The near-diagonal band therefore has \(\nu\otimes\nu\) mass \(O(\delta+\varepsilon/\delta)\), and the same bound holds for the original measure on the retained set. Outside the band the Rayleigh weights are bounded below by \(c\delta\), so the \(L^1\) sign loss there is \(O(\varepsilon/\delta)\). Rank the projective angles into a uniform \(U\), breaking ties by an auxiliary coordinate if necessary. The fold signs give a switched order \(S\); it agrees with the sine sign except on projective ties, already inside the near band. Taking \(\delta=\sqrt\varepsilon\) yields the asserted error to \(S\), and the balancing lemma finishes. The case \(\varepsilon=0\) follows from the exact equality statement in the [sharp norm theorem](https://github.com/eliottcassidy2000/math/commit/be765daa729bbc8b79c7c695abeb5f0518b28bcb).

## Sharpness with a balanced field

On the uniform circle, zero out the carousel whenever the angular difference is within \(h\) of a multiple of \(\pi\). The new convolution kernel is still balanced. Its first harmonic eigenvalue in absolute value is \(2\cos(h)/\pi\). It remains the largest for all sufficiently small \(h\): the original next harmonic is \(2/(3\pi)\), and the convolution perturbation has operator norm at most its row \(L^1\) mass \(2h/\pi\). Thus the deficit is of order \(h^2\). Every carousel is saturated \(\pm1\) almost everywhere, so its \(L^1\) distance to this example is at least the zeroed area \(2h/\pi\). This proves sharpness for the bounded-kernel problem, not merely for the distance to a switch orbit. The result does not optimize the full Fredholm determinant.

## Three archive prompts

- [Petersen angular stability](https://github.com/eliottcassidy2000/math/commit/18abb6c6a74e9f92f698950d23919d1a6908d6a0): charge near-boundary pairs separately from well-separated pairs.
- [Short cyclic-arc pair batches](https://github.com/eliottcassidy2000/math/commit/6ac7c9a584a3a8460971c5ab1f46c0521e9b89f6): retain the freedom to move a cyclic cut before assigning the signs of the pieces.
- [LRC far-correction Fourier discrepancy](https://github.com/eliottcassidy2000/math/commit/40f75bebe95e1a544ea6cc6e533abe9768a68a70): use the square-summable harmonic budget, not an absolute sum over modes. The Fejér test here only needs that finite Fourier budget.
