# Sparse positive images can have Haar laws at every finite modulus in the truncation limit
December 10, 2026. Strengthen the [weighted thin forest](https://github.com/eliottcassidy2000/math/commit/ed5f2bda24647e58158fa613471cde705ed831b9): not only do all congruences pass, the laws of finite truncations converge to the uniform law at **every** fixed modulus despite the arbitrarily small positive-image exponent. This is stronger than onto, and different from almost-sure convergence of the infinite sum at other primes.

Fix the Haar-cover prime \(p\), pure \(p\)-power exponents \(e_i\ge2\), and coefficients \(c_i=p^{b_i}q_i^{e_i}\) with distinct primes \(q_i\ne p\). At \(p\), assume the native progressions cover all nonnegative addresses as in the thin forest. Let \(\mu_{J,m}\) be the law of \(\sum_{i\le J} c_i X_i^{e_i}\bmod m\) for independent uniform input residues mod \(m\).

For the \(p\)-power part \(p^a\) of \(m\), the law is exactly uniform once every conductor through \(p^a\) has its covered leaf in the truncation. This follows from the exact null-band cover, and the coefficients \(q_i^{e_i}\) are removable by unit changes of inputs. For a prime \(\ell\ne p\), at most one coefficient is not a unit at \(\ell\); all exponents are tame at \(\ell\). For a unit coefficient and primitive conductor \(\ell^n\), \(n\ge2\), stationary phase on the unit inputs leaves only the mass \(1/\ell\) of multiples of \(\ell\), so the magnitude of that slot's Fourier coefficient is at most \(1/\ell\). This bound is uniform in \(n\) and \(i\).

At conductor \(\ell\), the input residues 0 and 1 have probabilities \(1/\ell\) each and yield distinct phases. Expanding the squared magnitude via two independent inputs gives the uniform contraction
\[
 |\widehat\mu_{\rm slot}|^2\le1-\frac{4}{\ell^2}\sin^2(\pi/\ell).
\]
Indeed the two ordered cross-pairs between input 0 and input 1 lose at least \(2(1-\cos(2\pi/\ell))/\ell^2\) from the trivial upper bound 1. Let \(\theta_\ell\) be the maximum of \(1/\ell\) and the square root of the displayed bound. It is strictly below 1. For each nontrivial \(\ell\)-power frequency the whole truncation is therefore bounded by \(\theta_\ell^{J-1}\). In the CRT factors the input residues are independent, so the same bound holds for every full frequency that is nontrivial on that factor. Frequencies nontrivial only at \(p\) are already zero after the address condition.

Thus if \(m\) has any prime factor other than \(p\), finite-group Parseval gives
\[
 \|\mu_{J,m}-\mathrm{Unif}_m\|_{\rm TV}
 \le \tfrac12\sqrt{m-1}\ \bigl(\max_{\ell\mid m,\ \ell\ne p}\theta_\ell\bigr)^{J-1}
\]
after the \(p\)-part is addressed; for pure \(p\)-power moduli the distance is exactly zero. This also describes a weak profinite limit. Sample independent Haar inputs in \(\widehat{\mathbb Z}\) for each **finite** truncation. Their output laws converge weakly to Haar on \(\widehat{\mathbb Z}\), since cylinder functions factor through finite moduli and determine weak convergence on the compact inverse limit. The sums themselves need not converge at \(\ell\ne p\).

Apply this to the weighted thin forests with delayed coefficient thresholds. All of their finite-modulus limiting laws are the same, even when their positive integer hit counts have arbitrarily small upper growth exponent. Hence even the whole collection of profinite limiting distributions, not just congruence feasibility, omits the positive-height budget.
