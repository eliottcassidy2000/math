# Four octahedra suffice for density one

December 10, 2026. Transfers the [short-range four-tetrahedron estimate](pollock_four_tetrahedra_retained_difference_20261210.md) to the octahedral cubic; it complements the repository's [pointwise eight](pollock_octahedral_universal_eight_20261209/README.md) and [seven-term prefix/tail](pollock_seven_two_sided_bounds_20261209/README.md). No priority claim is made.

Write \(O(y)=(2y^3+y)/3\). For every \(\epsilon>0\), all but \(O_\epsilon(X^{59/60+\epsilon})\) positive integers \(N\le X\) are sums of four positive octahedra, one with index \(O(X^{4/15})\). Also at least
\[
 \left(1-\frac{\Gamma(4/3)^3}{4}-o(1)\right)X
\]
integers up to \(X\) require exactly four octahedral summands. In particular more than three quarters of the integers need four despite the conjectural worst case being seven. These statements do not settle that worst case.

## Pointwise local factors

Use \(g(y)=2y^3+y\) and target \(3N\). For \(p\ge5\), the smooth-fiber calculation from the [tetrahedral discriminant note](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md) applies to this polynomial with one sign change in the bad rails. At infinity the cubic is still smooth. In the affine chart a critical index is \(\pm1/\sqrt{-6}\), its value under \(g\) is twice that index divided by three, and their sum has squared value \(-2h^2/27\), with \(h\in\{-4,-2,0,2,4\}\). Since the target is \(3N\), the only possible bad primes divide
\[
 D_{\mathrm{oct}}(N)=N(243N^2+8)(243N^2+32).
\]
At good primes, the smooth cubic threefold-minus-surface count gives the same \(1+O(p^{-3/2})\) factor and no higher primitive conductor terms. At bad primes \(g'(y)=6y^2+1\) has only simple roots, giving \(|A(p^j,N)|\le16p^{-j}\) by the same stationary-phase argument.

Every prime has a nonsingular point, with small fixed primes uniformly bounded away from zero. For \(p\ge7\) use the cubic image lower bound \(\lceil p/3\rceil\), Cauchy–Davenport on three images, and (when \(p\equiv2\bmod3\)) two distinct image values from nonsingular fourth inputs. At \(p=5\) the values on \(0,1,-1\) are three different values at nonsingular inputs, so even the three-fold image covers. At \(2\) the identity \(g(x)-g(y)=(x-y)(1+2(x^2+xy+y^2))\) gives a permutation at all levels. At \(3\), \(g\equiv0\bmod3\) and \(g'\) is a unit; on each residue mod three, \(g/3\) gives a digit-by-digit permutation. Thus at the admissible target \(3N\) the \(2,3\) factors are \(1,3\). Exactly the same summation over divisors of the bad discriminant gives a pointwise lower bound \(\gg(\log\log(10N))^{-C}\) and a weighted absolute tail \(O_{\delta,\epsilon}(N^\epsilon Q^{-1/2+\delta})\).

## Analytic transfer

For \(X<N\le2X\), use long length \(P=\lfloor (2X)^{1/3}\rfloor\) and short length \(L=\lfloor P^{4/5}\rfloor\). The first three smooth long sums have equal-coordinate solutions bounded away from the ends of \((0,1)\) in normalized indices, since \(3\cdot2P^3 t^3\approx3N\). The fourth uses a positive compact short weight. The real density and the completed major contribution are respectively \(\asymp L\) and \(\gg L(\log\log X)^{-C}\). The two-scale Poisson completion uses only the smooth cutoffs and the leading \(P^3\) oscillation, so it has the same two arcs with cutoffs \(L^{1-\delta}\) and \(P^{1-\delta}\).

The retained mixed moment proof uses only the factorization of \(g(x+h)-g(x)\) by \(h\), its strictly increasing quadratic in \(x\) on the positive long interval, and the second difference
\[
 g(x+h+k)-g(x+h)-g(x+k)+g(x)=6hk(2x+h+k).
\]
Thus all the divisor estimates used for the tetrahedral cubic carry over directly, giving \(O_\epsilon(P^\epsilon(PL^2+P^{-1}L^{9/2}))\) for the mixed sixth moment. The cubic Weyl, Hölder, and Bessel calculations now give the same saving \(P^{-1/20+\epsilon}\) in the exceptional count, hence \(X^{59/60+\epsilon}\). This establishes the four-term assertion and the short-index claim.

## Why three cannot be the density-one answer

Any number expressible using at most three positive octahedral summands can be padded with zeros, and arises from an unordered nonnegative triple. In ordered triples the set \(\sum_i O(y_i)\le X\) has size
\[
 \frac32X\,\operatorname{vol}\{(t_1,t_2,t_3)\ge0:\ t_1^3+t_2^3+t_3^3\le1\}
 +o(X)
 = \frac32X\,\Gamma(4/3)^3 +o(X).
\]
This is a Riemann-sum volume; the linear term has lower order and the volume follows by \(u_i=t_i^3\) and the Dirichlet integral. The triples with a repeated entry or a zero contribute \(O(X^{2/3})\), so the number of unordered triples is at most \((\Gamma(4/3)^3/4+o(1))X\). Distinct triples can collide and only reduce the number represented. Subtract the density-zero exceptions to four to obtain the lower bound on how many require exactly four. Log convexity of \(\Gamma\) between \(1\) and \(2\) gives \(\Gamma(4/3)<1\).
