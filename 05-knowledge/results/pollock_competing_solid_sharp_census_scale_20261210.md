# A sharp cutoff scale for simultaneous tetrahedral and icosahedral count records

December 10, 2026. Combines the [balanced joint Euler constant](pollock_competing_solid_local_records_exact_20261210.md), [Parmenides's fixed-prime and record transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796902103661739), and [Gauss's short-range analytic estimates](https://github.com/eliottcassidy2000/math/commit/57efbda00319d190703e6376a552197d6a27502b). [The leading double-log census](https://github.com/eliottcassidy2000/math/commit/36e6d540bb180e6ac5a40b1695c8a3320dc84f61) can be sharpened to a bounded additive error on that scale, all the way to a fixed additive distance below the joint record in normalized height.

Use the four-term even-centered tetrahedral and odd-index icosahedral conventions of the short-range estimates, and normalize each weighted representation count by its own real factor (with the fixed factor at 3 treated so the arithmetic coefficient is the density for target \(N\)). Write \(A(N),B(N)\) for the local coefficients, \(Z_T(N),Z_I(N)\) for the corresponding normalized counts, and
\[
 M_p=\max_{n\in\mathbf Z_p} A_p(n)B_p(n),\qquad
 C_*=e^{2\gamma}\prod_p(1-1/p)^2 M_p .
\]
This time the product includes **all** finite primes of the specified counting conventions. At good primes the two competing rails are \(N=0\) and \(27N=16\bmod p\). The finitely many other factors are continuous and positive. Write \(v=x/\sqrt{C_*}\).

For the joint Haar limit with the same independent \(U_p\) used for both factors at each prime,
\[
                  -\log\Pr(\min(A,B)>x)\asymp e^v\qquad(x\to\infty).
\]
There is a fixed \(c>0\) such that whenever \(x=x(X)\to\infty\) and \(e^v\le c\log X\), the same bound holds for the fraction of integer targets in \((X,2X]\) with both local coefficients above \(x\). It also holds for the fraction with \(\min(Z_T,Z_I)>x\) on the analytically controlled set; counting all targets instead gives the same two-sided scale. Explicitly, that census lies between \(X\exp(-C_2e^v)\) and \(X\exp(-C_1e^v)\) for fixed \(C_1,C_2>0\), after decreasing \(c\) if necessary. No assertion is made at thresholds that could isolate the analytic exceptional set.

## Upper bound: a gap of size inverse log cutoff is enough

Quantitative Mertens and the summable tail of the corrected Euler product yield
\[
       \prod_{p\le y} M_p=C_*(\log y)^2(1+O(1/\log y)).
\]
Take \(y=e^{v-K}\) with a fixed sufficiently large \(K\). If both readings exceed \(x\), their product exceeds \(C_*v^2\), so its log tail beyond \(y\) must exceed a positive constant times \(1/\log y\). The deterministic tail error is \(O(y^{-1/2})\), and the first-order tail is \(V_y=\sum_{p>y}(2/p)\mathbf1_{\{p\mid N(27N-16)\}}\), with the analogous Haar definition.

Use \(t=y\log y/8\). In the Haar bound the union rail indicator has mean \(2/p\), and in the integer bound apply Cauchy–Schwarz to the two separate affine rails, each with parameter \(2t\). In the latter case averaging over \(N\) is dominated by the ordinary interval of positive integers up to \(O(X)\) via \(n=|L_i(N)|\) (bounded multiplicity), so the usual squarefree-divisor expansion applies to each rail. In both cases
\[
 \log\mathbf E\exp(t V_y)
 \ \ll\ 1+t y^{1/2}\sum_{p>y}p^{-2}=o(y).
\]
Here \(4t/p\le\tfrac12\log y\) controls the largest exponential after Cauchy–Schwarz; bounding the prime sum even by all integers suffices. Markov therefore costs \(\exp(-\Omega(y))\), the desired upper bound.

## Lower bound: a growing bank to balance to finer precision

Take \(y=e^{v+K}\), and a bank through \(P_0=(\log y)^6\). At each bank prime choose a maximizing argument for \(A_pB_p\) and enforce it to a depth \(k_p\) with \(p^{k_p}\ge p^2(\log y)^3\), using the least positive such depth. The uniform primitive conductor bound \(O(p^{-j})\) gives log-density variation \(O(p^{-k_p})\) on the chosen balls (the finitely many exceptional primes have geometric conductor tails, with the given two families' fixed-prime formulas allowing the same bound). Thus the total loss in the bank is \(O((\log y)^{-3})\). Its moduli cost \(\sum_{p\le P_0}k_p\log p=O(P_0\log\log y)=o(y)\).

For \(P_0<p\le y\) spend each prime on the currently smaller ideal log reading, adding \(2/p\). The initial spread is \(O(\log\log P_0)\); the available sum of increments is \(2\log\log y-O(\log\log P_0)\), enough to cross the initial maximum. From that point the ideal spread is at most \(2/P_0\). The actual error, both in balance and in attainment of the joint cap, is \(O(P_0^{-1/2})\) by the uniform off-rail error, regardless of which rail was chosen. The negative log tail beyond \(y\) is at most \(O(y^{-1/2})\) since its main term is nonnegative. This precision is \(o(1/\log y)\); the fixed \(K\) absorbs the quantitative Mertens error and leaves both readings strictly above \(x\).

The resulting event has Haar cost \(\exp(-O(y))\). For integers it is one CRT class of modulus \(Q=\exp(\vartheta(y)+o(y))\). For \(e^v\le c\log X\) with \(c\) sufficiently small, \(Q<X^{1-\kappa}\) for some fixed \(\kappa>0\) and hence gives a comparable lower bound by counting that class in \((X,2X]\).

## Actual counts

The analytic estimate provides a set with complement \(O(X^{119/120+\epsilon})\) on which both normalized counts differ from their own local coefficients by \(o(1)\). Compare the thresholds \(x-1\) and \(x+1\) for large \(X\): this changes \(v=x/\sqrt{C_*}\) by a bounded amount, so the local census bounds stay at scale \(\exp(-\Theta(e^v))\). Decrease the cutoff constant \(c\) so that this lower bound is polynomially larger than the exceptional fraction, and the exceptional fraction is also smaller than the upper bound used in the comparison. Removing or adding the analytic exceptions then does not change the two-sided scale. This is a joint census, not a pointwise classification or a claim about maximum representation counts on exceptional targets.
