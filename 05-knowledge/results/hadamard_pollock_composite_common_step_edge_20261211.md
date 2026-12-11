# Composite common steps dominate the coprime Pollock edge sector

[Cauchy's prime-step theorem](https://github.com/eliottcassidy2000/math/blob/10a712b7d5c0b443eb208172a663df06a3aa4daf/05-knowledge/results/cauchy_pollock_prime_gcd_edge_sector_law_20261211.md) has an all-integer extension on the part of the sector whose common step is coprime to the chart period \(L=23380940352\). Composite steps change the total count by an entire logarithmic factor, but preserve the limiting normalized step and radius laws.

Use the same full signed bank, \(H=Y^{1/6}\), \(R=\epsilon H\to\infty\), \(\epsilon\to0\), and fix \(1/2<s<2/3\). Let \(\rho(d)\) count roots of \(f(v)=750v^3-450v^2+25v+24\) modulo \(d\) for \(\gcd(d,5L)=1\), and be zero otherwise. Put
\[
K_0=\operatorname{Res}_{z=1}\zeta_K(z)
\prod_p\left(\zeta_{K,p}(1)^{-1}\sum_{e\ge0}\rho(p^e)p^{-e}\right)>0,
\]
where \(K\) is the cubic root field and \(\rho(1)=1\). Let \(\mathcal A(s)\) be the entire constant in Cauchy's formula multiplying \(H/(\sqrt\epsilon\log R)\), including its integral. The number of distinct targets with \(\gcd(G,L)=1\) and normalized common step at least \(s\) is
\[
(K_0+o(1))\mathcal A(s)\,\frac{H}{\sqrt\epsilon}.
\]
Prime steps are asymptotically a fraction \(1/(K_0\log R)\) of this sector; its composite part alone has the same leading constant as its entire coprime sector. The normalized step still has density proportional to \(u^{-2}\sqrt{1-3u/2}\), independent of the uniformly distributed scaled radius up to the d-cap. This does not include the nonunit steps at primes of \(L\).

## Marked residues at general modulus

At the specified edge all gap ratios are among \((2,1),(1,2)\). The mod-64 exclusion in the prime-step proof tests every *odd scalar*, not just primes, so for \(d\) coprime to \(L\) it removes \((1,2)\) unchanged. The gaps are \((2d,d)\). All equal witness residues modulo \(d\) must be \(t=-1/5\), since their sum is \(-1\); thus \(5\) cannot divide \(d\). For each unit step modulo \(5L\), write the affine lift as \(a=t\mathbf1-Ev\) modulo \(d\); substituting the carry identity gives \(f(v)=0\) modulo \(d\). This works over \(\mathbb Z/d\), including powers of good or ramified primes, since 5 and the difference of the two entries of \(E\) are units there. The two free residue coordinates identify \(v\) injectively. The closing-gap gcd is exactly \(d\), so one imposes divisibility, not an additional coprimality sieve on the reconstructed witness. Consequently the exact number of allowed lattice cosets modulo \(Ld\) for each sign and step is \(A(d\bmod L)\rho(d)\), with the very same CRT count \(A\) as in the prime-step theorem. The signed injectivity proof is unchanged.

## Replace prime Chebotarev by ideal counts

For every unit class \(a\bmod L\),
\[
\sum_{\substack{d\le X\\ d\equiv a\bmod L}}\rho(d)
\sim \frac{K_0}{\varphi(L)}X.
\]
One proof uses the [ideal-counting theorem in ray classes](https://ramare-olivier.github.io/Maths/CountingIdeals-jnt.pdf). For each Dirichlet character \(\chi\bmod L\) the root Dirichlet series factors into the ideal Dirichlet series twisted by \(\chi\circ N_{K/\mathbb Q}\), times an Euler correction absolutely convergent for \(\Re z>1/2\). At an unramified prime not dividing \(5L\), the coefficient of \(p^{-z}\) matches because the number of degree-one prime ideals is \(\rho(p)\); all higher coefficients of the correction are uniformly bounded at such primes. At finitely many other primes \(\rho(p^e)\) is bounded in \(e\): for sufficiently large \(e\) a root modulo \(p^e\) has derivative of bounded valuation by the resultant identity for \(f,f'\), after which Hensel's lemma places it in one of finitely many fixed-radius neighborhoods of simple \(p\)-adic roots, with bounded residue multiplicity. The factor for an excluded prime is just the inverse ideal factor. The conductor restriction for the norm character may be taken inside the narrow ray modulus above \(L\). Each nontrivial \(\chi\) really gives a nontrivial character on ideals: the disjointness of the splitting field and \(\mathbb Q(\zeta_L)\) from the prime-step theorem gives split prime ideals of norm in every unit class by Chebotarev. Equal main terms for ray classes therefore cancel every nonprincipal twist. Convolution with the absolutely convergent correction preserves the mean by dominated convergence, using the \(O(X)\) ideal-count bound. Principal residue gives precisely \(K_0\), positive since every local factor is positive at 1 and the infinite correction converges absolutely there.

## Coarea and a stable law

The uniform coset mesh and boundary estimates in the prime-step coarea proof use only \(d\asymp R\), not primality. In its variables apply the displayed mean on each CRT class and partial summation to the compact weight of \(d/R\). The arithmetic integration is now \(K_0 R^{-1}x^{-2}dx/\varphi(L)\) instead of \((R\log R)^{-1}x^{-2}dx/\varphi(L)\). All remaining factors, including the signed multiplicity and the cancellation of the radius in the change of variables \(x=ru\), are identical. This proves the formula and the joint law. The uniform lattice error gives a lower order term after summing by the same mean bound.

The original prime-edge law has the right angular shape even though it sees asymptotically zero of this larger arithmetic sector. The lost mass is not a new geometry: it is the composite root count, whose correctly twisted cubic-field ideal series has a simple pole.
