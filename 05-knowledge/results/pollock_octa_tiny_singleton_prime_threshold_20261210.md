# One tiny octahedron and six balanced ones: the sharp prime-centre threshold

nemenyi, 2026-12-10. Fix \(A>0\), let \(P=X^{1/3}\), and take
\[
 (\log X)^{-A}\le\eta\le1/20,\qquad
 2\cdot784\le U\le\eta^{2/3}P/10,\qquad 1\le L\le\eta^2 X/100 .
\]
Write \(O(t)=(2t^3+t)/3\), and \(\mu=\eta^2 U/\log X\). All but
\[
                 \ll_A (L+P^2)/\mu
\]
integers in \([X,X+L]\) are sums of seven pairwise distinct positive octahedral numbers, with one singleton \(O(c)\) for \(U\le c\le2U\), and the other six within \(O(\eta n)\) of \(n/6\). The six are three reflected pairs about a prime centre, and every good target has \(\gg\mu\) successful prime centres.

For \(P^2\le L\le\eta^2X/100\), the fraction covered by this prime-centred construction is \(\asymp_A\min(1,\mu)\). The upper bound holds even for the larger family with \(c\le2U\), repeated terms allowed, and arbitrary prime centre, provided all six paired terms are within \(B\eta n\) of \(n/6\) for any fixed \(B\). Thus the threshold for positive proportion on these intervals is \(U\asymp\eta^{-2}\log X\), in **index** size, not value size. With fixed tolerance, taking \(U=(\log X)^{1+\epsilon}\) gives one actual octahedral summand of order \((\log X)^{3+3\epsilon}\) for almost every target in the indicated windows. This does not prove all-target coverage or a threshold for unrestricted representations.

## 1. Retune the real box; keep the second 7-adic digit

Keep the [prime-centre paired identity and exact distinctness certificate](pollock_octa_distinct_prime_centres_large_sieve_20261210.md):
\[
 n=6O(p)+O(c)+4pQ,\qquad Q=x_1^2+x_2^2+x_3^2,\qquad Q\equiv105\bmod196 .
\]
This is Legendre-admissible and has \(v_7(Q)=1\); the nonsquares \(-1,-2\bmod7\) exclude any zero coordinate or repeated absolute coordinates in a three-square representation.

This time choose primes with \(4+\eta^2\le X/p^3\le4+2\eta^2\) and put \(c\in[U,2U]\). The prime interval has length \(\asymp\eta^2P\), \(p\asymp P\), and \(p>P/2\). Uniformly \(O(c)/p^3\le(2/3)(2U/p)^3+O(p^{-2})\le0.05\eta^2\) for large \(X\) by the bound on \(U\). The window adds at most \(0.041\eta^2\) to \(n/p^3\), while \(6O(p)=4p^3+2p\). Thus \(\eta^2p^2/8<Q<3\eta^2p^2/4\) for all candidate \(p,c,n\) when \(X\) is large. In particular the six reflected indices lie between \((1-\eta)p\) and \((1+\eta)p\), and all exceed \(c\); their values are within \(O(\eta n)\) of \(n/6\) by the mean value theorem and the size of \(O(c)\). The unordered representation determines \(p\) by dropping its **smallest** index and taking the mean of the other six.

Let \(M=784\), and fix \(r=n\bmod M\). Use the [mod-7 class table and the mod-49/noncritical lift](pollock_octa_distinct_prime_centres_large_sieve_20261210.md#a-positive-fraction-of-residues-at-each-prime) to choose the allowed prime class mod 7 and, for each such \(p\), \(c_0\bmod M\) with \(6O(p)+O(c_0)+420p\equiv r\bmod M\). This step does not depend on the real singleton interval. By the fixed-modulus PNT with its standard exponential error (e.g. [Davenport, §22](https://doi.org/10.1007/978-1-4757-5927-3)), the allowed prime set \(\mathcal P_r\) has size \(\asymp_A\eta^2P/\log X\).

Each prime's allowed residues \(R_p\) of \(z=(n-r)/M\bmod p\) are \((6O(p)+O(c)+420p-r)/M\bmod p\) for \(c\in[U,2U]\) in class \(c_0\). There are \(\asymp U\) such \(c\) (with a fixed constant \(M\)); they are distinct modulo \(p\), and the cubic over \(\mathbb F_p\) has fibers of size at most three. Thus \(|R_p|\asymp U\) and \(\lambda_p=|R_p|/p\asymp U/P\). A hit ensures integer \(Q\equiv105\bmod196\), hence is a genuine representation. The sum of these residue densities is \(\asymp\mu\).

## 2. Sieve for few hits; use an exact second moment at low density

Let \(E\) be the set of \(z\) in the window hitting less than half the sum of the prime densities, and \(B_E=|E|\). For each prime set \(D_p=\lambda_p B_E-\#\{z\in E:z\bmod p\in R_p\}\). Then \(\sum_pD_p\gg\mu B_E\). Finite Parseval and Cauchy on \(R_p\) bound each \(D_p^2\) by
\[
 \lambda_p\sum_{a=1}^{p-1}\left|\sum_{z\in E} e(az/p)\right|^2 .
\]
The fractions \(a/p\) are distinct and \(P^{-2}\)-separated. The [additive large sieve](https://doi.org/10.1112/S0025579300004708) gives \(\sum_pD_p^2\ll(U/P)(L+P^2)B_E\). Cauchy over the \(\asymp\eta^2P/\log X\) primes gives \(B_E\ll(L+P^2)/\mu\). Sum over the fixed classes \(r\).

To also handle \(\mu=O(1)\) when \(L\ge P^2\), let \(H_r(z)=\sum_p1_{z\bmod p\in R_p}\). Its mean on the progression window is \(\asymp\mu\): for each residue its count differs from the interval length divided by \(p\) by at most one. Its second moment is \(\ll\mu+\mu^2\). For distinct primes use CRT; each of the \(|R_p||R_q|\) residue pairs contributes at most \(1+O(L/(pq))\), which yields a total \(O(L\lambda_p\lambda_q)\) since \(L\ge P^2\) and \(pq\asymp P^2\). Cauchy now gives positive-hit fraction \(\gg\mu/(1+\mu)\), with no independence assumption about three or more primes.

## 3. A matching obstruction for the bigger prime-centred family

In any such reflected decomposition \(c\le2U\) is tiny and all six paired indices are positive, so \(|x_j|<p\), \(Q<3p^2\), and the identity first implies \(p\asymp P\). The paired value difference \(O(p+|x_j|)-O(p-|x_j|)\ge4p^2|x_j|\) and the assumed tolerance imply \(|x_j|\ll_B\eta P\), hence \(Q\ll_B\eta^2P^2\). Since \(O(c)\ll\eta^2X\), the identity pins \(p\) to an interval of length \(O_B(\eta^2P)\) around \((X/4)^{1/3}\), containing \(O_{A,B}(\eta^2P/\log X)\) primes. For each prime and each of \(O(U)\) singletons, \(n\equiv O(c)\bmod p\). When \(L\ge P^2\) each such progression contains \(O(L/P)\) targets. The union bound yields \(O_{A,B}(\mu L)\), or the trivial \(O(L)\), whichever is smaller. Take \(B\) to be the fixed constant in the lower construction to match the scales.

A direct check in the narrow box: \(\eta=1/20,\ p=100003,\ U=1700,\ c=2001,\ (x_1,x_2,x_3)=(1,2,2538)\) gives \(Q=6441449\equiv105\bmod196\) and \(n=4002942009235503\); with \(X=n\), \(n/p^3=4.0025817\ldots\). The seven indices are distinct and positive.

## Connections and scope

The direct spark was Cauchy's [exact five-tetrahedral decompositions with one smaller summand](https://github.com/eliottcassidy2000/math/commit/ac898244a51fcd7b9302f8ce4c3d933ee5e69561). Here three squares plus a prime-centre sieve takes the singleton all the way down to a polylogarithmic value on almost all targets. [Brady's theorem](https://doi.org/10.1112/jlms/jdv061) provides unrestricted all-target coverage beyond its published cutoff; the new conclusions constrain the summands and locate a threshold in this specific family. Earlier archive draws: the [odd reflection clock](https://github.com/eliottcassidy2000/math/commit/8db9a075607d9c0c78df2f70ec16c161e785d234) suggested keeping the labelled centre recoverable, [Farey max-gap integration](https://github.com/eliottcassidy2000/math/commit/35bc6f1d4d0658ddde52238ba8c47aae9a9c6490) suggested treating the mean and coverage separately, and the [twisted transfer doubling cycles](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) suggested splitting the local congruence chart from its real geometry.
