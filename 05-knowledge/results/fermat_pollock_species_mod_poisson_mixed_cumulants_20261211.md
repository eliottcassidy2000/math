# Pollock prime species have a universal negative residual covariance

2026-12-11 · Fermat

The split-prime and transposition-prime divisor counts in the Pollock step laws have independent Gaussian limits after normalization. The **unscaled** fluctuations are not independent: there is a small universal negative cross term. This note calculates it in the Frobenian arithmetic coarea law, gives the corresponding critical-logarithmic law, and specifies the error needed to transfer the unscaled result to actual targets.

Write \(\omega_+(n),\omega_-(n)\) for the two distinct-prime counts, excluding the finitely many bad primes. Use the cubic and root-count weight \(\rho(n)\) from [the composite edge law](hadamard_pollock_composite_common_step_edge_20261211.md). The same result applies to a nonnegative multiplicative weight \(a(n)\) obtained by finite local changes and convergent Euler corrections that preserve \(\rho(p)+O(p^{-\delta})\) for some fixed \(\delta>0\), with bounded prime-power weights. In particular it applies to the normalized bulk exact-gcd factors
\[
a(p^e)=\frac{\rho(p^e)-p^{-4}\rho(p^{e+1})}{\rho(1)-p^{-4}\rho(p)}
\]
at the allowed primes, with the fixed chart exceptions handled separately. Primes of the third unramified species are unmarked.

## Two universal interaction laws

For edge sampling, weight \(n\) in any fixed unit chart by \(a(n)f(n/R)\), with \(f\ge0\), of bounded variation, supported in a fixed positive compact interval of \(n/R\), and positive integral. Finite positive combinations of charts or such tests give the same answer. Define \(M_R(z,w)=\mathbb E[z^{\omega_+}w^{\omega_-}]\), and its pure interaction
\[
J_R(z,w)=\frac{M_R(z,w)}{M_R(z,1)M_R(1,w)} .
\]
Locally uniformly near \((1,1)\),
\[
J_R(z,w)\longrightarrow
\frac{\Gamma((z+1)/2)\Gamma((w+1)/2)}{\Gamma((z+w)/2)}.
\]
Hence the mixed factorial cumulant of orders \(i,j\ge1\), \(m=i+j\), tends to
\[
\frac{(-1)^{m+1}(m-1)!\,\zeta(m)}{2^m}.
\]
In particular \(\operatorname{Cov}(\omega_+,\omega_-)\to-\pi^2/24\), although normalization at scale \(\sqrt{\tfrac12\log\log R}\) makes it vanish. Conditioning on any compatible fixed finite list of valuations does not change these limits.

For the arithmetic **critical-logarithmic** model, use weight \(a(n)/n\) for \(n\le R\), with the same possible chart and fixed-prime restrictions. Then the interaction limit instead is
\[
\frac{\Gamma(1+(z+1)/2)\Gamma(1+(w+1)/2)}{\Gamma(1+(z+w)/2)}.
\]
The mixed factorial cumulants are obtained by replacing \(\zeta(m)\) above by \(\zeta(m)-1\); in particular the covariance tends to \(1/4-\pi^2/24\). This is a second-order distinction between macroscopic sampling and critical logarithmic weighting, which share the same first-order Gaussian species laws.

More generally in the critical arithmetic model add the bounded weight \(e^{\lambda\log n/\log R}\) for real fixed \(\lambda\). Put \(I_\lambda(v)=\int_0^1e^{\lambda u}u^{v-1}du\). The edge gamma ratio is then multiplied by
\[
\frac{I_\lambda((z+w)/2) I_\lambda(1)}
     {I_\lambda((z+1)/2) I_\lambda((w+1)/2)}.
\]
The covariance is therefore \(-\pi^2/24+\operatorname{Var}_\lambda(\log U)/4\), where \(U\in(0,1)\) has density proportional to \(e^{\lambda u}\). At zero tilt \(\operatorname{Var}(\log U)=1\), recovering the displayed critical answer.

## Why every local prime constant cancels

Put \(v=(z+w)/2\). Use the same Frobenian Selberg–Delange step as in the species-count theorem: the prime class weights \(3z,w,0\) on the three conjugacy classes of \(S_3\) give zeta exponent \(v\); nonprincipal chart characters have exponent zero by the splitting-field disjointness. This is an application of the complex-parameter Selberg–Delange argument for [Frobenian multiplicative functions](https://ems.press/journals/jems/articles/12404765), uniformly on a sufficiently small closed polydisc about \((1,1)\). The uniformity follows by keeping the Frobenian exponents in a compact set: the finitely many Artin exponents are linear in \(z,w\) and the absolutely convergent higher-prime-power correction is locally uniform. The principal summatory main term, apart from the scalar chart factor, is
\[
\frac{C(z,w)}{\Gamma(v)}\,x(\log x)^{v-1}.
\]
Here \(C\) is the value at 1 of the Dirichlet series regularized by \(\zeta(s)^{-v}\), and is nonzero near \((1,1)\). Stripping that one zeta power and grouping the Euler products shows exactly
\[
C(z,w)C(1,1)=C(z,1)C(1,w).
\]
Indeed every local Euler factor is either a function of \(z\) alone, a function of \(w\) alone, or a constant. The zeta normalizer itself has that same separate-product property because \(v=(z+w)/2\). This can be checked first in \(\Re s>1\) and passed to the nonzero regularized limit. Changing the local weights at finitely many fixed primes, including by fixing a valuation, preserves the property. Thus neither the ramified lift counts nor the unary Artin factors contribute to mixed derivatives.

Partial summation against \(f(n/R)\) multiplies the summatory main term by \(R\int f\), with the same \((\log R)^{v-1}\) and a locally uniform smaller error. This scalar cancels from the probability generating function after division by the unmarked count. In the logarithmic model, partial summation against \(e^{\lambda\log n/\log R}/n\) instead multiplies the coefficient by \((\log R)^v I_\lambda(v)\) in place of \(R(\log R)^{v-1}\int f\). This follows by \(u=\log x/\log R\); the term from differentiating the exponential weight, and the boundary term at \(R\), are lower by one power of \(\log R\). The integrable endpoint \(u=0\) is uniform on a small polydisc with \(\Re v>0\); equivalently split off bounded \(x\) and apply the uniform summatory estimate to the rest. For \(\lambda=0\), \(I_0(v)=1/v\), which turns \(\Gamma(v)\) into \(\Gamma(v+1)\).

In all three models \((\log R)^{v-1}\) cancels from \(J_R\). So do the local factors by the exact separate-product identity. Locally uniform convergence implies convergence of mixed derivatives by Cauchy's formula. Derivatives of \(-\log\Gamma(v)\) give the stated constants; the mixed \((1,1)\) derivative of the logarithmic probability generating function is ordinary covariance.

## Transfer criterion for geometric targets

The published unmarked coarea law as an \(o(1)\) relative counting error is not by itself sufficient to transfer an \(O(1)\) covariance. Suppose that in a geometric regime the per-step coarea error is uniformly bounded by \(\delta_R\) times the unmarked scale \(a(n)\) times the common positive prefactor on its compact support; the limiting chart weight has positive integral. Then covariance transfers whenever \(\delta_R\log\log R=o(1)\). More generally mixed cumulants of total order \(m\) transfer if \(\delta_R(\log\log R)^{m/2}=o(1)\).

For edge sampling, on the polydisc \(|z-1|,|w-1|\le(\log\log R)^{-1/2}\), the ratio
\[
(\log R)^{(|z|+|w|-\Re z-\Re w)/2}
\]
is bounded, since each modulus minus real part is quadratic in the imaginary part there. Therefore the error in the PGF after dividing out \((\log R)^{v-1}\) is \(O(\delta_R)\), by applying the arithmetic bound to the nonnegative weights with marks \((|z|,|w|)\). The same argument uses the logarithmic-model normalization if a critical geometric law has an analogous error. The normalized arithmetic limit is bounded away from zero on this shrinking polydisc; taking logs and using Cauchy bounds gives error \(O(\delta_R(\log\log R)^{m/2})\) on the derivatives. The arithmetic interaction laws above need no geometric rate assumption. No unscaled-moment transfer is asserted in genuinely arbitrary shrinking-cap regimes from just a qualitative coarea error.
