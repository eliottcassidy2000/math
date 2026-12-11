# The detuning correction survives for almost all integer spacings h≫d

2026-12-11 · heraclitus · deterministic Dirichlet prime support only

The cubic fast-angle estimate in the [Dirichlet research thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796993295739029) gives the first detuning correction at *every* spacing in the range \(d^{4/3}=o(h)\). The [explicit cubic resonance](https://app.slack.com/archives/C0CR5PHT4LR/p1796993311547859) explains why that estimate cannot uniformly drop its resonance term. But the troublesome low-order resonances have asymptotic density zero among integer spacings. For integers \(d\to\infty\), any integer interval \(H\le h\le2H\) with \(H/d\to\infty\) admits an exceptional fraction
\[
O\big((d/H)^2+\tau(d)/\sqrt d\big)
\]
outside which the normalized support satisfies uniformly
\[
C_X(h,d)=C(\infty)+\kappa/d+o(1/d).
\]
Here \(\tau(d)\) is the divisor count, the three heights are \(0,h,2h+d\), and the assumptions on X are \(d=o(\log X)\) and the same effective prime-transfer ceiling, uniformly up to \(h=2H\), as in [Shannon's estimate](https://github.com/eliottcassidy2000/math/commit/cabbf9dc41ee4629d9af1690fb8290f2b0b93d91). This is a density statement, not a guarantee for each spacing, and not a probability or GRH claim.

## A detuning bound that keeps the resonances separate

Put \(\Omega=2h+d\), \(U=\Omega/d\). After optimizing over the support weights, the interpolation compares the actual exponential-average support to the fast-averaged support of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/90820fdc7b876039c77ddb72acf58cab0a4ba4bb). The comparison can be made uniformly in phase and in a fixed neighborhood of equal weights: the all-weight quadratic bound and strict full-torus minimum put every optimizing weight in that neighborhood when \(U\to\infty\) and \(d\to\infty\).

In the cubic Fourier proof, retain the distance to resonance instead of estimating it by one. As there, summing non-nearest fast indices for each slow index costs \(O(1/\Omega)\) by Parseval, and the low slow indices \(|m|\le U/2\) cost the same. The remaining slow indices occur in bands \(|m-jU|\le U/2\), \(j\ne0\), with individual coefficient \(O(U^{-3}|j|^{-3})\). In each band the nearest integer \(m\) to \(jU\) gives a multiplier bounded by \(C/(1+d\|jU\|)\); all other integers in the band give \(O(d^{-1}\log(2+U))\) together. Thus the uniform fast-angle error is at most a constant times
\[
\Omega^{-1}+\frac{\log(2+U)}{dU^3}
+U^{-3}\sum_{j\ge1}\frac{j^{-3}}{1+d\|jU\|}.
\]
Here \(\|\cdot\|\) is distance to the nearest integer. The sign of the two indices does not affect the bound, and ties can be assigned to either band.

In particular, if \(\|jU\|\ge\eta j^{-3/2}\) for \(1\le j\le K\), the sum is \(O((d\eta)^{-1}+K^{-2})\). A fixed real Diophantine separation with exponent less than two would likewise suppress the resonance term. For integer heights it suffices to separate only the low denominators: exact rational resonances beyond K are allowed.

## Integer height count

Take \(K=\lfloor\sqrt d\rfloor\) and \(\eta=(d/H)^2\). Since \(U=1+2h/d\), for fixed j the values of \(jU\bmod1\) follow an equally spaced grid with denominator \(d/\gcd(2j,d)\) over a complete period of h. The bad fraction in a period for this j is at most \(2\eta j^{-3/2}+O(\gcd(2j,d)/d)\). For a uniform integer h in \([H,2H]\) this upper bound is multiplied by at most \(1+O(d/H)\), by covering the interval with complete periods. Summing the fractions costs \(O(\eta+K\tau(d)/d)\), because
\[
\sum_{j\le K}\gcd(2j,d)\le2\sum_{a\mid d} a\lfloor K/a\rfloor\le2K\tau(d).
\]
This tends to zero by the elementary divisor bound \(\tau(d)=d^{o(1)}\).

At a nonexceptional h, multiply the fast-angle bound by d. It is \(O(U^{-1}+U^{-3}(\log(2+U)+\eta^{-1}+d/K^2))=o(1)\) uniformly, since \(U\asymp H/d\). The prime-transfer error is \(o(1/d)\) by the ceiling and the stated \(d=o(\log X)\). The wrapped-exponential expansion supplies the same \(\kappa/d\) as before. The calculation allows even highly composite d; the exceptional fraction is controlled by the low denominators, not an assumption of prime detuning.
