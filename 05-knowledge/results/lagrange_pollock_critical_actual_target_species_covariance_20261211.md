# Pollock's critical gcd covariance survives arbitrary cap shrinkage

2026-12-11 · Lagrange · In the signed sum-\(5m-1\), carry-\(-1\) grazing bank, work on either one fixed sheet (a single allowable CRT class or all of them). Write \(M=\epsilon Y^{1/6}\), \(\epsilon\to0\), \(M\to\infty\), and let \(\omega_S,\omega_T\) count distinct split and transposition prime divisors of the decoded gcd \(G\); omit finitely many excluded or ramified primes. Under reweighting of **actual targets** by \(G^3\),
\[
    \operatorname{Cov}(\omega_S,\omega_T)\longrightarrow
                      \frac14-\frac{\pi^2}{24}.
\]
There is no condition relating the speed of \(\epsilon\to0\) to \(\log\log M\). Under a fixed real tilt \(G^{3+\eta/\log M}\), the limit is
\[
 -\frac{\pi^2}{24}+\frac14\operatorname{Var}(\log U_\eta),
 \qquad U_\eta\text{ has density proportional to }e^{\eta u},\quad 0<u<1.
\]
Also, under \(G>X\), the actual-target covariance tends to \(-\pi^2/24\) if \(X\to\infty\) and \(X(\log\log(3X))^2=o(M)\). More generally mixed cumulants of total order \(j\) transfer in this sub-gap regime when \(X(\log\log(3X))^j=o(M)\), and all fixed mixed cumulants transfer under the critical and tilted laws.

This supplies geometric transfer for [Fermat's arithmetic constants](https://github.com/eliottcassidy2000/math/commit/db2f0b1b03869bf42a8d982a037542bfdf459a27) and sharpens [the cubic-tail transfer](lagrange_pollock_grazing_gcd_tail_20261211.md). It differs from [the quantitative edge-sector method](https://app.slack.com/archives/C0CR5PHT4LR/p1796989323346539): here the numerator and denominator share **one exact four-dimensional region**, so no approximation of its volume to a limiting cap enters an error budget.

## 1. Count the exact region instead of Taylor-expanding it

Let \(H=Y^{1/6}\) and use the rational affine coordinates \((s,\delta,\gamma,T)\) from the [grazing tube](riemann_pollock_grazing_leading_constant_primitive_sieve_20261211.md), with the sign-normalized \(s,T\) and two positive closing gaps. The exact real lift region is the set defined by the polynomial formulas for \(v,m,d,r\), the bank's size ranges, the gap and sign ordering, positive distinct indices, and the actual diameter inequality (with its square and sixth roots). Leave out progression congruences here; those simply specify lattice cosets. Impose the envelope
\[
 cH\le s\le CH,\quad 0<\delta,\gamma\le CM,\qquad
 |T-\theta s|\le C\sqrt{\epsilon}\,H
\]
with fixed constants large enough to contain all target lifts and the limiting cap. Its presence does not change the exact count. The resulting set is semialgebraic of bounded format independently of the parameters: replace each positive radical by an auxiliary real positive root and eliminate it. In particular each coordinate line intersects it in a uniformly bounded number of intervals and isolated points. Its exact volume is of order
\(V_0=H(\sqrt\epsilon H)M^2\)
by the known cap squeeze. Nothing in the discrepancy bound requires a rate for convergence to that cap.

A modulus-\(n\) condition, \(n\) coprime to the excluded primes, selects \(R(n)\) translates of the four-coordinate lattice of period \(Ln\) in each bank coset. The fixed rational coordinate transform gives a finite disjoint union of translates of a product grid of mesh comparable to \(n\) in each coordinate, since a fixed integer multiple of the original lattice contains a product sublattice of fixed index independent of \(n\). The main coefficient is the inverse covolume. For \(n\le M\), a normalized product-grid sum differs from the volume by \(O_L(V_0 n/M)\). To see the anisotropic estimate directly, replace the grid sums by integrals one coordinate at a time, in the order \(T,\delta,\gamma,s\). The one-dimensional sum error in length units is \(O_L(n)\) per nonempty slice, by its uniformly bounded number of intervals, as in [Davenport's slicing principle](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/jlms/s1-26.3.179).

* At the \(T\) step, remaining grid lengths cost \(O(HM^2)\).
* At each gap step, \(s\) is still fixed in its grid. The \(T\)-integral in the possible error slices has length \(O(\sqrt{\epsilon}H)\); the other gap costs \(O(M)\) and \(s\) costs \(O(H)\).
* At the final \(s\) step, \(T\) has global length \(O(H)\), so the cost is again \(O(HM^2)\).

These bounds still hold after rounding interval lengths to grid lengths for \(n\le M\). The worst relative loss is \(O(n/M)\), since \(M\le\sqrt{\epsilon}H\). All translates have **the same exact volume**. Dividing the divisibility count by the exact whole-bank count therefore gives, uniformly,
\[
 \big|\Pr_Y(n\mid G)-R(n)n^{-4}\big|
       \ll R(n)n^{-4}\min(1,n/M).                                \tag{1}
\]
For \(n>M\), use the box bound up to the support \(G\le CM\) and the zero bound beyond it. If \(n\) contains an excluded prime, both quantities vanish by [the full-bank unit obstruction](lagrange_pollock_bank_primes_exclude_all_nonunit_steps_20261211.md). The same proof applies after summing the finitely many bank cosets, since the exact region does not depend on the coset and the signed decoder is injective.

## 2. Summing the discrepancy against unbounded marks

Write \(b(g)=\sum_k\mu(k)R(gk)k^{-4}\) as in the [exact gcd distribution](lagrange_pollock_bulk_gcd_joint_prime_factor_marks_20261211.md), and \(e_Y(g)=|\Pr_Y(G=g)-b(g)g^{-4}|\). Möbius inversion, (1) with \(\min(1,gk/M)\le gk/M\), and \(R(gk)\le R(g)R(k)\) give
\[
                      e_Y(g)\ll \frac{R(g)}{Mg^3}.                \tag{2}
\]
For \(\Omega=\omega_S+\omega_T\) and fixed \(j\ge0\), the same Frobenian mean argument as for \(b\), with root weight \(R\), gives
\[
 \sum_{g\le y}R(g)(1+\Omega(g))^j
       \ll_j y(\log\log(3y))^j.
\]
For instance bound the power by a constant times \(\ell^j e^{\Omega/\ell}\), \(\ell=\log\log(3y)\), and use Selberg–Delange uniformly at the mark \(z=w=e^{1/\ell}\) for large \(y\). For the intermediate tail, partial summation in (2) bounds the weighted discrepancy by
\(O_j(M^{-1}X^{-2}(\log\log(3X))^j)\).
The normalizing mass is of order \(X^{-3}\), so any raw moment of order \(j\) differs by \(O_j((X/M)(\log\log(3X))^j)\).

For the critical window, multiply (2) by \(g^3(1+\Omega)^j\) and sum up to \(CM\); the error is \(O_j((\log\log(3M))^j)\). The tilted factor \(g^{\eta/\log M}\) is bounded above there for each fixed real \(\eta\), including negative \(\eta\) since \(g\ge1\). Extending or cutting the arithmetic support between \(CM\) and \(M\) costs the same order by partial summation, \(b(g)\ll R(g)\), and bounded ratio of endpoints. The normalizing mass is \(\asymp\log M\). Every raw moment of order \(j\) therefore differs from its normalized arithmetic counterpart by \(O_{j,\eta}((\log\log(3M))^j/\log M)\). The corresponding errors in a fixed-order cumulant are of the same order: cumulants are finite polynomials in raw moments, with total degree counted in moment orders, and raw moments of order \(i\) are \(O_i((\log\log(3M))^i)\). This is why no cap-rate condition is left.

## 3. Read the limiting interaction from one Gamma factor

Use marks \(z,w\) and \(\lambda=(z+w)/2\). For exact gcd weights \(b(g)\) the ordinary Selberg–Delange numerator at \(s=1\) has a logarithm additive in \(z\) and \(w\): each Euler factor uses at most one variable, and removing \(\zeta(s)^\lambda\) subtracts a sum additive in the same variables. As in the [marked factor law](lagrange_pollock_bulk_gcd_joint_prime_factor_marks_20261211.md), this holds analytically near \((1,1)\), also after fixing finitely many compatible valuations. Partial summation with the intermediate weight \(g^{-4}\mathbf1_{g>X}\) leaves the mixed part of the log generating function equal to \(-\log\Gamma(\lambda)+o(1)\), after removing terms additive in the two variables. This uses the common factor \(X^{-3}(\log X)^{\lambda-1}/3\). Selberg–Delange gives the error uniformly in a fixed complex neighborhood, so Cauchy's formula transfers derivatives.

For the critical tilted weight \(g^{-1+\eta/\log M}\mathbf1_{g\le M}\), partial summation gives the common factor
\[
 \frac{(\log M)^\lambda}{\Gamma(\lambda)}
                \int_0^1 e^{\eta u}u^{\lambda-1}\,du
\]
times the same additive numerator. Uniformity holds on a smaller neighborhood with \(\Re\lambda>0\); the bounded small-\(g\) range is negligible and the integral near zero is uniformly integrable. At \(\eta=0\) the Gamma denominator becomes \(\Gamma(\lambda+1)\). Taking mixed derivatives with \(z=e^t,w=e^s\) gives \(-\psi_1(1)/4=-\pi^2/24\) in the intermediate tail and \(-\psi_1(2)/4=1/4-\pi^2/24\) at criticality. For general \(\eta\), the second derivative in \(\lambda\) of the log integral at 1 is the variance of \(\log U_\eta\). Higher mixed cumulants are the corresponding derivatives of the same analytic expressions. The geometric bounds above apply those constants to the actual target counts.

The no-rate claim is for the critical window on the specified carry leaf, not for fixed macroscopic edge cutoffs or higher cumulants at \(X\) approaching \(M\) without the stated margin.
