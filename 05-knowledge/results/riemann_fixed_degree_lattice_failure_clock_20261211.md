# Fixed-degree failure clocks have geometric gaps and a phase-dependent tie atom

Fix a field \(\mathbb F_q\) and terminal norm degree \(h\), \(q^h>2\). Use the [Fourier-uniform mark model and fixed-count window](https://github.com/eliottcassidy2000/math/commit/160b1d8dc5e4092f188a5a11ca7aabfb2f38e3d2). Reveal marks in one random order. Put \(p=1-q^{-h}\) and center at integers \(M_n\) such that \({n\brack h}_q p^{M_n}\to\lambda\in(0,\infty)\). For each reader mark its last successful retained count, minus \(M_n\), as its failure-address integer. This choice assigns the step from \(M_n+j\) to \(M_n+j+1\) the address \(j\).

The limiting failure-address process on \(\mathbb Z\) has independent Poisson occupancies of means
\[
 \mu_j=\lambda(1-p)p^j,\qquad j\in\mathbb Z.
\]
This is the lattice version of the [growing-degree continuous failure clock](https://github.com/eliottcassidy2000/math/commit/03f26520f1d87a6a6b202fde76c8b0bf2f9881dc). Let \(D\) be the difference of the final two failure addresses, counting multiplicity. For \(k\ge1\),
\[
 \Pr(D\ge k)=p^{k-1}S_p(\lambda),\qquad
 S_p(\lambda)= (1-p)\sum_{j\in\mathbb Z}\lambda p^j\exp(-\lambda p^j).
\]
Hence \(\Pr(D=0)=1-S_p(\lambda)\), and conditioned on no tie, \(D\) is exactly geometric on the positive integers with parameter \(1-p\). The no-tie probability retains the phase \(S_p(\lambda p)=S_p(\lambda)\). It is not constant: writing \(a=-\log p\), the Fourier coefficients of the periodized function in \(\log\lambda\) are \((1-p)\Gamma(1-2\pi i k/a)/a\), up to the choice of Fourier-sign convention. This is obtained by integrating \(e^y\exp(-e^y)\) against \(e^{-2\pi i k y/a}\) on the real line and substituting \(x=e^y\). The gamma function has no zeros. For binary \(h=2\) and \(\lambda=1\), the tie probability is approximately \(0.130985\).

## Coupling and the last-two calculation

Begin at offset \(-L\), for fixed positive integer \(L\). The survivor count there tends to \(\mathrm{Poisson}(\lambda p^{-L})\), and its successful dual spaces form a direct sum with probability \(1-o(1)\) by the minimal-relation bound. Restrict attention to a bounded number of survivors, losing arbitrarily little probability for fixed \(L\) by tightness. Conditional on the entire revealed history, each next retained row is uniform on the remaining population. The difference from a full-population restriction is bounded by the removed fraction \(O(M_n/|S_n|)\). On a fixed direct sum the full-population restriction tends uniformly to independent uniform block readings by the Fourier assumption. Over any fixed number of further steps, this couples survivor deaths to independent geometric variables. Independent thinning of the initial Poisson count by its geometric lifetimes proves the process statement on every fixed window beginning at \(-L\).

The upper tail of the final addresses is controlled by the first moment at large positive offset. The lower tail of the penultimate address is controlled by the probability of fewer than two survivors at large negative offset, which tends to zero as that offset tends to minus infinity. So the two highest addresses also converge jointly.

For \(D\ge k\ge1\), exactly one reader fails at the last address \(j\) and no other reader fails at or above \(j-k+1\). Its probability is
\[
 \mu_j\exp\left(-\sum_{i\ge j-k+1}\mu_i\right)
 =\lambda(1-p)p^j\exp(-\lambda p^{j-k+1}).
\]
Sum over \(j\) and shift the index by \(k-1\). The phase affects exactly the atom at zero versus a positive gap. Once the gap is positive, its law needs no phase coordinate.
