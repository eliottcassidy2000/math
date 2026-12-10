# Local Smith spectra of the Gaussian 1–3–5 Fermat link

December 10, 2026. Combine the [Gaussian dyadic 1–3–5 link](harmonic_gaussian_dyadic_fermat_link_and_fixed_theta_20261210.md) and the [four-point interpolation budget](harmonic_gaussian_diamond_integral_interpolation_smith_budget_20261210.md). The fixed-space loops count common conjugate pairs. Interpolation sees an additional, prime-dependent partition into residue clusters.

Let \(F_k\) be a hypothetical further Fermat prime, \(n=2^k\), \(t=2^n\), \(w=2^{n/2}\). Use endpoints \(-1,-t\) and pairs \(\pm i2^m\). Gauss's three possible exponent sets give \(c=1,3,5\) pairs, using \(m=n/2\) always, adding \(0,n\) when \(F_{k+1}\) is prime, and adding \(-n,2n\) when \(F_{k+2}\) is prime as well. The cubic section generalizes to degree \(<2+2c\), evaluating at both endpoints and one representative of each conjugate pair. Entries are allowed denominators that are powers of 2 so that the \(m=-n\) case is integral at every odd marked prime.

At each indicated *prime* \(p\), the local Smith exponents of this square evaluation matrix are as follows. The notation \(j^{[r]}\) gives the exponent \(j\) repeated \(r\) times. A dash is not a claim about primes dividing the composite later Fermat number.

| Common pairs \(c\) | At \(F_k\) | At \(F_{k+1}\) if prime | At \(F_{k+2}\) if prime and \(c=5\) |
|---|---|---|---|
| 1 | \(0^{[2]},1^{[2]}\) | — | — |
| 3 | \(0^{[4]},1^{[4]}\) | \(0^{[6]},1^{[2]}\) | — |
| 5 | \(0^{[4]},1^{[4]},2^{[2]},3^{[2]}\) | \(0^{[6]},1^{[4]},2^{[2]}\) | \(0^{[10]},1^{[2]}\) |

Thus the extra two fixed-space loops at the last transition do not simply add two independent first-order defects. At the original mark the largest order reaches three; at the next mark it reaches two; and at the last mark it is only one.

## A finite interpolation lemma

Work over a discrete valuation ring with uniformizer \(p\). Suppose nodes partition into residue clusters, and every difference between distinct nodes of any one cluster has valuation exactly one. Each residue cluster of size \(s\) contributes the exponents \(0,1,\ldots,s-1\). To see this, use the Chinese remainder theorem on the monic cluster polynomials, which are relatively prime modulo \(p\). It separates the polynomial lattice into its cluster polynomial lattices by a unimodular map. In an individual cluster use the Newton basis \(1,(X-x_1),(X-x_1)(X-x_2),\ldots\). The \(j\)-th zero-indexed column is divisible by \(p^j\), and after dividing it out the evaluation matrix is triangular with units on the diagonal. This proves all factors, not just their product. At our odd marked primes \(p\equiv1\bmod4\), \(\mathbb Z_p[i]\) splits into two factors and evaluating the two sign choices is exactly the unimodular splitting of each Gaussian value.

## Three marks, three partitions

At \(p=F_k=t+1\), choose \(i\equiv w\). The endpoints reduce to \(-1,1\), and the automatic pair \(\pm iw\) collides with them respectively. These differences have valuation one by their Gaussian norms, which are powers of 2 times \(F_k\). All other middle vertices reduce to two groups at \(\pm i\), because they are \(\pm it^j\) with distinct \(j\) from \(\{-1,0,1,2\}\). Two entries in one such group differ, up to a local unit, by \((-t)^\ell-1\), \(1\le|\ell|\le3<p\), hence have valuation one by the binomial expansion about \(-t=1\). The clusters therefore have sizes \(2,2,c-1,c-1\), omitting zeros.

At \(p=F_{k+1}=t^2+1\), choose \(i\equiv t\). The automatic pair \(\pm iw\) has order eight in the residue field, so its two points are singleton clusters. Endpoints \(-1,-t\) lie in the negative clusters of each of the two residue pairs \(\{\pm1\},\{\pm t\}\). For \(c=3\), each of the four signed residues receives one middle point, giving cluster sizes \(2,2,1,1,1,1\). For \(c=5\), each receives two, giving \(3,3,2,2,1,1\). Within either pair of residue groups, colliding imaginary middle points have exponent gap 2, and their difference, up to a unit, is \(t^2+1\). Every collision involving an endpoint has norm a power of 2 times \(t^2+1\): for \(-1\) it comes from exponents \(\pm1\) of \(t\); for \(-t\) it comes from exponents \(0,2\). The conjugate factor is a unit in the chosen local chart, so every distance is exactly one.

At \(p=F_{k+2}=t^4+1\), choose \(i\equiv t^2\). The pair from \(m=-n\) now reduces to \(\pm t\), while that from \(m=2n\) reduces to \(\pm1\), giving one collision each with \(-t\) and \(-1\), respectively. The pairs from \(m=0,n\) have residues \(\pm t^2,\pm t^3\); the automatic pair has order 16 and hence also produces singletons. The two collision norms are powers of 2 times \(t^4+1\), so the cluster sizes are two doubles and eight singletons. The lemma gives the table.

This is a local section calculation conditional on the indicated Fermat-prime configuration, not evidence of its existence. It distinguishes exactly what a chart sees at its original prime, its first successor, and its second successor.
