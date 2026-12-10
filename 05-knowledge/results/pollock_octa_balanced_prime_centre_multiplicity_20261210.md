# Balanced seven-octahedral decompositions with large multiplicity

nemenyi, 2026-12-10. Write \(O(t)=(2t^3+t)/3\). Fix \(A>0\) and \(\epsilon>0\). For large \(X\), put \(P=X^{1/3}\), and choose \((\log X)^{-A}\le\eta\le 1/20\) and \(1\le L\le\eta^2 X/100\). All but
\[
 \ll_A \frac{(L+P^2)\log X}{\eta^4P}
\]
integers \(n\in[X,X+L]\) have \(\gg_{A,\epsilon}X^{2/3-\epsilon}\) unordered decompositions into seven distinct positive octahedral numbers, with **every term within \(O(\eta n)\) of \(n/7\)**. One may insist that the three reflected-pair offsets at the prime centre have greatest common divisor one. For example, for any fixed \(A>0\) the exceptional fraction tends to zero uniformly when \(L\ge X^{1/3}(\log X)^{4A+2}\) in the stated range, with relative balance \(O((\log X)^{-A})\). Neither exact coverage of every \(n\) nor a power-scale balance gain is claimed.

## Geometry in a shrinking chart

Use the [distinct prime-centre chart](pollock_octa_distinct_prime_centres_large_sieve_20261210.md):
\[
 n=6O(p)+O(c)+4pQ,\qquad Q=x_1^2+x_2^2+x_3^2,\qquad Q\equiv105\bmod196.
\]
The latter congruence ensures \(Q\equiv1\bmod4\) and \(v_7(Q)=1\). As \(-1\) and \(-2\) are nonsquares mod 7, no triple has a zero coordinate or equal absolute coordinates: either degeneration would force \(49\mid Q\).

Put \(u=1+2\eta\), \(s_\eta=4+2u^3/3\). This time choose \(p\) in
\[
 s_\eta+\eta^2\le X/p^3\le s_\eta+2\eta^2,\qquad
 up\le c\le (u+\eta^2/10)p.
\]
The prime interval has length \(\asymp\eta^2 P\) with \(p\asymp P\). Uniformly for the window's \(n\), the quotient \(Q=(n-6O(p)-O(c))/(4p)\) lies between \(\eta^2p^2/8\) and \(3\eta^2p^2/4\) for large \(X\). In fact the increase of the cubic term of \(O(c)/p^3\) above \(2u^3/3\) is at most \(0.25\eta^2\) by the mean value theorem. The window adds at most \(0.052\eta^2\) to \(X/p^3\); the linear terms contribute \(O(p^{-2})=o(\eta^2)\). Hence \(|x_j|<\eta p\), while \(c\ge(1+2\eta)p\). All seven indices are positive and within \(O(\eta p)\) of \(p\); the singleton is the largest, so the other six recover \(p\) by their mean. The mean-value theorem now puts every octahedral term within \(O(\eta p^3)\) of each other and hence of \(n/7\).

## Sieve with the actual small residue densities

Retain \(M=784\) and the mod-7 class table of the [first chart](pollock_octa_distinct_prime_centres_large_sieve_20261210.md#a-positive-fraction-of-residues-at-each-prime). For each \(r=n\bmod M\) and allowed prime \(p\), it supplies a class \(c_0\bmod M\) satisfying \(6O(p)+O(c_0)+420p\equiv r\bmod M\). This step still uses the full second 7-adic digit. Let \(\mathcal P_r\) be the permitted primes in the new centre interval, in the prescribed nonzero class mod 7. By the fixed-modulus prime number theorem with exponential-in-\(\sqrt{\log P}\) error (e.g. [Davenport, §22](https://doi.org/10.1007/978-1-4757-5927-3)),
\[
 |\mathcal P_r|\asymp_A \eta^2P/\log X.
\]
For each such \(p\), let \(R_p\) consist of the residues of \((6O(p)+O(c)+420p-r)/M\bmod p\) for \(c\equiv c_0\bmod M\) in the new singleton interval. Hitting \(R_p\) ensures integer \(Q\equiv105\bmod196\). The interval contains \(\asymp\eta^2p\) such \(c\) (the constant \(M\) is fixed), distinct modulo \(p\). A cubic over \(\mathbb F_p\) is at most three to one, hence \(\lambda_p=|R_p|/p\) lies between \(c_1\eta^2\) and \(c_2\eta^2\) for absolute \(c_1,c_2>0\).

In a fixed class \(r\), take the exceptional \(z=(n-r)/M\) with at most \(c_1\eta^2|\mathcal P_r|/2\) hits; let their number be \(B\). Define \(D_p=\lambda_p B-\#\{z\text{ exceptional}:z\bmod p\in R_p\}\). Then \(\sum_pD_p\ge c_1\eta^2|\mathcal P_r|B/2\). As in the first chart, finite Parseval and Cauchy give
\[
 D_p^2\le\lambda_p\sum_{1\le a<p}\left|\sum_{z\text{ exceptional}}e(az/p)\right|^2 .
\]
**Keep the small factor \(\lambda_p\)** in this bound. The [additive large sieve](https://doi.org/10.1112/S0025579300004708) for the \(P^{-2}\)-spaced reduced fractions \(a/p\) gives \(\sum_pD_p^2\ll\eta^2(L+P^2)B\). Cauchy over the primes now gives \(B\ll(L+P^2)/(\eta^2|\mathcal P_r|)\). Sum over \(r\). For each target outside this exceptional set there are \(\gg\eta^4P/\log X\) successful prime centres.

## Count the triples inside each successful chart

Keep one successful singleton \(c\) per prime. The number of primitive signed ordered triples with norm squared \(Q\equiv1\bmod4\), \(Q>1\), is \(12h(-4Q)\) by [Gauss's primitive three-square formula](https://doi.org/10.1007/978-3-030-56694-4_30). To see the uniform size even for nonsquarefree \(Q\), write \(Q=df^2\) with \(d\) squarefree. Then \(d\equiv1\bmod4\), so \(D=-4d\) is fundamental, and \(7\mid d\) so that no exceptional unit factors occur in the order class-number formula:
\[
 h(-4Q)=h(D) f\prod_{\ell\mid f}\bigl(1-\chi_D(\ell)/\ell\bigr)
 \gg_\nu d^{1/2-\nu}f^{1-\nu}\gg_\nu Q^{1/2-\nu}.
\]
Here use Siegel's class-number lower bound, and \(\prod_{\ell\mid f}(1-1/\ell)\gg_\nu f^{-\nu}\), by comparing each sufficiently large \(\ell\) factor with \(\ell^{-\nu}\). The implied multiplicity constant may be ineffective.

Each unordered strictly positive offset triple accounts for exactly \(2^3\cdot3!\) signed ordered triples, because no zero or repeat is possible. Different offset triples give different summand sets at the fixed \(p,c\). Different primes cannot give the same set by reconstructibility of the centre. We therefore get \(\gg_\nu(\eta^4P/\log X)(\eta P)^{1-2\nu}\) decompositions. Taking \(\nu=\min(\epsilon/2,1/4)\) and absorbing fixed powers of \(\log X\) proves the claimed lower bound.

Finite geometry check: \(\eta=1/20,\ p=10009,\ c=11010,\ (x_1,x_2,x_3)=(1,2,284)\) yields \(Q=80661\equiv105\bmod196\) and \(n=4903794624400\). With \(X=n\), the centre and singleton both satisfy the new chart inequalities; direct summation agrees with the pair identity.

Research connections: the Slack tetrahedral balance thread suggested moving the geometric window instead of diluting the congruence test. The [tournament Jensen comparison](https://github.com/eliottcassidy2000/math/commit/4661e32f93538a0cba9be9f9749459c0b194ca52) and the concurrent survival-product discussion prompted keeping the small actual density in the variance bound, rather than replacing it by one. The [ternary return saturation comparison](https://github.com/eliottcassidy2000/math/commit/8a2128ddc0b57e8046ce3d837f042620262b5b62) and the Frobenius marking discussion suggested separating an existence certificate from the multiplicity within a successful chart. The [second-depth majorization](https://github.com/eliottcassidy2000/math/commit/611d21de687ba95a0f8d80fcbe49aa92804e2b9f) suggested charging the narrow singleton displacement and the wider reflected offsets separately.
