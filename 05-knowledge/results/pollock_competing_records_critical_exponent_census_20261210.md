# A critical-budget census for competing Pollock records

**PROVED.** Let \(A_i(N)=\prod_p A_{i,p}(N)\) be \(m\ge2\) positive local products as in the [competing-record theorem](pollock_competing_solid_local_records_exact_20261210.md): for all sufficiently large primes,
\[
 \log A_{i,p}(N)=2\,\mathbf1_{p\mid L_i(N)}/p+O(p^{-3/2}),
\]
where the fixed nonconstant affine forms \(L_i\) have distinct rational roots, and the finitely many other local factors are positive continuous functions. Include those fixed primes in the joint cap \(M_p=\max_u\prod_i A_{i,p}(u)\) and set
\[
 C_*=\lim_{y\to\infty}(\log y)^{-2}\prod_{p\le y}M_p .
\]
Let \(a_i>0\) with **\(\sum_i a_i=1\)**, fix \(\lambda_i>0\), and put \(\Lambda=\prod_i\lambda_i\) and \(L=\log\log X\). If \(0<\Lambda<C_*\), then
\[
 \#\{X<N\le2X:\ A_i(N)\ge\lambda_i L^{2a_i}\ \text{for every }i\}
 = X\exp[-(\log X)^{\sqrt{\Lambda/C_*}+o(1)}] .
\]
If \(\Lambda>C_*\) there are no such targets for all sufficiently large \(X\). No strict census at equality is asserted. Thus at the critical exponent budget it is the **product of the requested constants**, not their individual split, that sets the rarity exponent.

For the tetrahedral and icosahedral odd-branch competition, the same result holds on the controlled set for the two *actual normalized smooth counts* in the [Platonic transfer theorem](pollock_platonic_four_density_and_record_competition_20261210.md), using the corresponding local factors and including their fixed-prime bank.

## Upper bound

Let \(\rho=\sqrt{\Lambda/C_*}<1\), and fix \(0<\beta<\rho\). Cap the primewise products through \(y=(\log X)^\beta\): their product is \((1+o(1)) C_*\beta^2 L^2\). To reach all the thresholds the full product must be at least \(\Lambda L^2\), so the log tail above \(y\) must exceed a fixed positive constant. Its uniform summable error is \(O(y^{-1/2})\). The variable part is \(V_y=\sum_{p>y} (2/p)\sum_i\mathbf1_{p\mid L_i(N)}\).

The exponential moment at parameter \(y\) is \(O(1)\) on the dyadic interval. Indeed, use Hölder across the finitely many affine forms, and bound the average for each one by an average over ordinary integers up to \(O(X)\), since \(N\mapsto |L_i(N)|\) has bounded multiplicity. In the squarefree divisor expansion, each divisor costs \(O(1/d)\) on this unrestricted interval, so the moment is bounded by a constant times
\[
 \prod_{p>y}\left(1+(e^{2my/p}-1)/p\right)=\exp(O_m(y\sum_{p>y}p^{-2}))=O_m(1).
\]
Chernoff bounds the fraction by \(O(\exp(-c_\beta y))\). If \(\Lambda>C_*\), the uniform product record bound \(C_* L^2(1+o(1))\) from the same cap argument at \(y=\log X\) already excludes every target.

## Lower bound with unequal allocations

Fix \(\rho<\beta<1\) and again use \(y=(\log X)^\beta\). Through a large fixed bank of primes, choose finite-digit neighborhoods approximating the **joint** local maxima. Write \(\ell_i\) for their log readings at the chosen centers. The remaining primes through \(y\) each supply a single increment \(2/p\), to whichever rail is selected. With \(B(y)\) their total increment, prescribe ideal log readings
\[
 u_i=\log\lambda_i+2a_i\log L+d(y),\qquad
 d(y)=\frac{\sum_i \ell_i+B(y)-\log\Lambda-2\log L}{m}.
\]
The numbers \(u_i-\ell_i\) all diverge, and they sum to \(B(y)\). Partition the primes consecutively, stopping each of the first \(m-1\) allocations at its required partial sum up to one prime increment. The last allocation absorbs the bounded discrepancy; for a large bank these errors are arbitrarily small. Since the primewise selected rail is within \(O(p^{-3/2})\) of the joint log cap and \(\beta>\rho\), the common slack \(d(y)\) is positive and bounded away from zero once the bank is chosen sufficiently accurately. Errors from all assigned rails and the lower bound for the unsigned tail after \(y\) are smaller than this slack.

The assigned rails and the bank make one CRT class of modulus \(\exp((1+o(1))y)=X^{o(1)}\). Every target in that class meets the thresholds, so its size is \(X\exp[-(\log X)^{\beta+o(1)}]\). Taking \(\beta\) down to \(\rho\) in the lower estimate and up to \(\rho\) in the upper estimate proves the census.

## Transfer and a boundary statement

On the controlled analytic set the normalized smooth counts differ from their local factors by \(o(1)\), and the deleted set has polynomially smaller cardinality than this census. Since every requested scale tends to infinity, use thresholds with arbitrarily small fixed relative slack in the two directions and send that slack to zero. This transfers the exponent without assuming anything about counts at the discarded targets.

At \(\Lambda=C_*\), replace strict thresholds by the existence of targets with simultaneous readings asymptotic to \(\lambda_i L^{2a_i}\). The same allocation at \(y=c\log X\) with fixed sufficiently small \(c>0\) gives these along every sufficiently large dyadic interval, by making the bank errors arbitrarily small and using a diagonal choice. Here the CRT progression still has \(X^{1-c+o(1)}\) targets, enough for the controlled analytic transfer when \(c\) is smaller than its exceptional-set saving. This identifies the exact asymptotic tradeoff surface, but not the number of strict threshold hits on it.
