# All early-rate minimizers for full-unit Gaussian carry quotients

December 11, 2026. In the [weighted Gaussian quotient](kaczynski_collatz_weighted_quotient_mixing_and_tuning_20261211.md), the [early-window correction](https://github.com/eliottcassidy2000/math/commit/bc90df8e67b93b0db74b1dea61d8ced01af68dc9) is governed exponentially by the largest correlation between two different rotated means. Here is the complete minimizer condition when the available colors are all unit sign orbits modulo odd \(d\). This applies if \(H\cup(-H)=(\mathbb Z/d)^\times\), even if \(H\) itself is only the square subgroup. Equal allocation need not be uniquely optimal. For the literal **49 clock** the tied rate minimizers form a full triangle, and their exact likelihood is an average of seven independent seven-rotation likelihoods. None of the results asserts the all-window TV minimizer.

Normalize the energy to one. Split each sign orbit evenly, and write its mass as the resulting sign-even probability \(w(a)\) on \(U_d=(\mathbb Z/d)^\times\). Extend \(w\) by zero off the units. The correlation at offset \(j\) is
\[
                 r_w(j)=\sum_{a\in U_d}w(a)\cos(2\pi aj/d).
\]
If \(j\) has conductor \(m=d/(d,j)\), averaging \(r_w(j)\) over its unit-multiplier orbit always gives \(\mu(m)/\varphi(m)\), independently of \(w\). Indeed the numerator is the sum of the primitive \(m\)-th roots, equal to \(\mu(m)\) by inclusion–exclusion over divisors. Uniform allocation makes this an equality at every offset. Thus the minimum possible maximum correlation is
\[
                 R_d=\max_{\substack{m\mid d\\m>1}}\frac{\mu(m)}{\varphi(m)}.
\]
For any minimizing allocation all offsets in a conductor attaining \(R_d\) must equal \(R_d\), since their average already equals it. All other offsets need only be at most \(R_d\). These equalities are what can be inverted.

## Prime and prime-power moduli

For \(d=p\) prime, \(R_d=-1/(p-1)\), all offsets are active, and Fourier inversion gives the unique equal allocation. For \(d=p^k,\ k\ge2\), \(R_d=0\). All conductors \(p^2,\ldots,p^k\) are active; hence the Fourier transform of \(w\) must vanish there. Equivalently \(w\) is the uniform lift of a probability \(\bar w\) on \(U_p\), and the remaining inequalities are \(\widehat{\bar w}(j)\le0\) for all \(j\ne0\). The sign-even spectra satisfy
\[
 \sum_{j=1}^{(p-1)/2}\widehat{\bar w}(j)=-1/2
\]
because \(\bar w(0)=0\). Conversely **every** nonpositive spectrum with that sum gives a strictly positive \(\bar w(a)\) on all nonzero \(a\) by Fourier inversion: the inverse is \(p^{-1}[1+2\sum_j r_j\cos(2\pi a j/p)]\), and every cosine in the negative weighted sum is strictly less than one. So the entire minimizer region is a simplex of dimension \((p-3)/2\), with sign-orbit mass vertices
\[
             \frac2p(1-\cos(2\pi ja/p)),\qquad j=1,\ldots,(p-1)/2.
\]

For \(d=49\), the literal \(A/B=2^{180}/3^{86}\) has residue 25 and order 21, and \(-1\) is outside its square subgroup. Thus all 21 sign orbits are available. The minimizing triangle has seven equal representatives above each base sign-orbit weight on \(U_7/\{\pm1\}\). The interior has exactly the 42 conductor-49 offsets tied at the maximum, giving \(49\cdot42/2=1029\) closest unordered pairs of Gaussian means. An edge of the triangle adds a zero conductor-7 Fourier coordinate and its negative, hence 49 more pairs. A vertex adds 98. The interior therefore ties at the first pair prefactor, while the boundary incurs extra pairs; that first correction does not distinguish the equal point from every other interior point.

The covariance of the underlying vector of Gaussian log-likelihoods at shifts \(\ell,\ell'\) is proportional to \(r_w(\ell-\ell')\). For the inflated weights it is zero unless \(\ell\equiv\ell'\bmod p^{k-1}\); within a congruence class it is exactly the \(p\)-rotation covariance for \(\bar w\). Consequently the full likelihood is distributed as the average of \(p^{k-1}\) independent, identically distributed \(p\)-rotation likelihoods with the same total energy parameter. This is an all-energy identity, rather than an all-energy optimizer claim.

## Moduli with at least two distinct primes

If \(p<q\) are the two smallest prime divisors and \(m=pq\), then \(R_d=1/((p-1)(q-1))\). Indeed these are the least two factors with positive nontrivial Möbius sign and smallest possible \(\varphi\); any other positive conductor has strictly larger \(\varphi\). The active offsets are exactly those at conductor \(m\).

The equality on those offsets says that the induced unit weights modulo \(m\) have constant Fourier transform on the *primitive* offsets. This forces their equidistribution: the Fourier matrix with row and column labels restricted to units modulo squarefree \(m=pq\) is the tensor product of the two nonzero-label prime Fourier matrices, up to CRT coordinate permutations and twists. At prime \(p\), its Gram matrix is \(pI-J\), which is invertible. The uniform unit marginal is one solution to the active equalities and invertibility makes it the only one. Thus the minimizing allocations are exactly those with uniform \(pq\)-marginal and all other conductor correlations \(\le R_d\). Near the equal allocation the latter inequalities are strict, so the minimizing region has dimension
\[
                         \frac{\varphi(d)-\varphi(pq)}2.
\]
For \(d=pq\) itself this is zero; for \(d=105\), the active conductor is 15 and the remaining dimension is 20. Just as for prime powers, all relative-interior points near equal have the same active pair count. The unobserved coordinates become visible only in corrections beyond the first closest-pair term.
