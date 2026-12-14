# Tate thickness from two incomplete reads: Witt fixed points and a Kummer slope

## Result

Let \(p\) be odd and let \(E_q/\mathbb Q_p\) be split Tate, with \(q=p^m\zeta(1+p)^b\), \(m>0,\ \zeta\in\mu_{p-1},\ b\in\mathbb Z_p\). Let \(K^{nr}\) be the union of the finite unramified extensions of \(\mathbb Q_p\). Two lossy reads jointly recover \(m=v_p(\Delta_{\min})\) and \(b\):

1. For each coefficient prime \(\ell\) and \(k\ge1\), the size of \(E_q(K^{nr})[\ell^k]\). Equivalently use the fixed-point Witt series of Frobenius on \(E_q[\ell^k]^{I_p}\), including \(p\)-power levels.
2. The isomorphism class of the **full rational** representation \(V_p E_q\), not its trace or semisimplification.

Neither read alone determines thickness. Even all finite torsion fixed-point counts over **all finite tame extensions** can agree for arbitrarily different thickness. No global comparison, height bound, or absolute shtuka follows.

## Proof and inverse

From [Tate's uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf), the \(N\)-torsion of \(\mathbb G_m/q^\mathbb Z\) maps to \(\mathbb Z/N\) by \([x]\mapsto j\) when \(x^N=q^j\). Over a field \(L\) its fixed points have size
\[
|\mu_N(L)|\,|\{j\bmod N:q^j\in (L^\times)^N\}|.
\]
Thus it measures a Kummer **content**, not just the two rational graded constituents.

For \(\ell\ne p\), all units of \(K^{nr}\) have \(\ell^k\)-th roots there by residue extension and Hensel, and the value group is unchanged. Therefore the size is \(\ell^{k+\min(k,v_\ell(m))}\). For \(\ell=p\) the size is \(p^{\min(k,c)}\), where \(c=\min(v_p(m),v_p(b))\) and \(v_p(0)=+\infty\). Indeed \(K^{nr}\) has no nontrivial \(p\)-power roots of unity, and the normalized valuations of \(p\) and \(\log(1+p)\) stay \(1\) at every unramified level. The logarithm identifies principal units with \(p\mathcal O\); hence the Kummer order at level \(k\) is \(p^{k-\min(k,c)}\). The same calculation proves this \(p\)-primary count already over \(\mathbb Q_p\).

The characteristic-zero extension of \(1\) by \(\mathbb Q_p(1)\) is represented by the Kummer vector \((m,b)\) in fixed valuation and logarithm coordinates. The cyclotomic subline is intrinsic since the two characters are distinct; automorphisms of the graded pieces rescale the vector by a nonzero scalar. Thus the rational representation determines the slope \(s=b/m\). Now
\[
v_p(m)=c-\min(0,v_p(s)).
\]
Together with the other coefficient-prime valuations this determines the positive integer \(m\), then \(b=ms\). The joint data above does not recover \(\zeta\). Infinite data are used as stated. If an external bound \(m\le H\) is known, the prime-to-\(p\) levels need only primes \(\ell\le H\) and levels with \(\ell^k>H\). For the \(p\)-part only, if the slope is known exactly, one already knows the obstruction modulo \(p^k\) from the base-field count at that level.

## Why Witt multiplication works here and why it is not enough alone

For the finite set \(X=E_q[\ell^k]^{I_p}\), put \(W_X(T)=\det(1-TF\mid\mathbb Z[X])^{-1}\). If the Frobenius permutation has \(d_j\) cycles of length \(j\), this is \(\prod_j(1-T^j)^{-d_j}\). Its \(n\)-th logarithmic ghost is \(|X^{F^n}|\), so \(|X|\) is their maximum (attained at any common multiple of the cycle lengths), and the cycle counts follow by Möbius inversion. Disjoint union is addition and Cartesian product gives ghost multiplication, i.e. the Big Witt multiplication in the usual inverse-determinant convention. This is the permutation-realization form of the root-product mechanism in [Barsky–Perez-Marco–Ramis, §§5–7](https://arxiv.org/html/2606.01395v2). It is a different read from the Euler factor.

For \(q_r=p^{p^r}(1+p)\), all these Witt series agree for all \(r\ge0\). For \(\ell\ne p\) the valuation condition forces \(j=0\) at every torsion level, so the Frobenius set is canonically the roots of unity. For \(p\), the primitive unit coordinate forces \(j=0\) and there are no nonidentity \(p\)-power roots of unity in \(K^{nr}\). Even after arbitrary finite tame extension \(L\), the prime-to-\(p\) assertion follows because \(v_L(q_r)=e(L/\mathbb Q_p)p^r\) has the same prime-to-\(p\) valuations independently of \(r\), and \(1+p\) is prime-to-\(p\) divisible already over the base. In the tame case these two facts alone do not give that the groups are just roots of unity: they give the **same sizes**. In detail \(p^{p^r}\) and \(p\) generate the same cyclic subgroup of \(L^\times/(L^\times)^{\ell^k}\), since \(p^r\) is invertible modulo \(\ell^k\). For the \(p\)-power assertion, pass from the maximal unramified subfield of \(L\) to \(L\). This extension has degree prime to \(p\); the norm shows the restriction map on Kummer classes modulo \(p^k\) is injective. Hence only \(j=0\) still occurs, and the torsion is \(\mu_{p^k}(L)\). This is blindness even if one queries every finite tame field separately.

There is an explicit wild probe at every depth: let \(F=\mathbb Q_p(\mu_{p^k})\), \(L_k=F((1+p)^{1/p^k})\). The classes of \(p\) and \(1+p\) are linearly independent in \(F^\times/F^{\times p}\). In fact a nontrivial monomial with exponents mod \(p\) is not a \(p\)-th power over the base, by valuation and logarithm. By the binomial irreducibility criterion at odd prime degree its root generates a degree-\(p\) extension, which cannot be Galois (otherwise it would contain \(\mu_p\)). Thus no root lies in an abelian extension \(F\). These two independent mod-\(p\) classes generate a free rank-two \(\mathbb Z/p^k\)-module in \(F^\times/F^{\times p^k}\): an alleged relation with common \(p\)-power factor can be divided down, absorbing the intervening roots of unity as \(p\)-th powers in \(F\). Equivalently, the two Kummer characters have surjective joint image mod \(p\), hence by Nakayama surjective joint image mod \(p^k\). Restricting to the kernel of the second character leaves the first surjective. For **every** \(q\) above, the principal unit class dies over \(L_k\) (its parameter \(b\) can be reduced mod \(p^k\) first), and the Teichmüller part has prime-to-\(p\) order. Therefore
\[
|E_q(L_k)[p^k]|=p^{k+\min(k,v_p(m))}.
\]
The field \(L_k\) depends only on \(p,k\), not \(q\). This is a second, entirely finite read that detects the truncated thickness but pays for a marked wild extension, not a height estimate.

## Exact finite-level Tate multiplier in the same chart

There is also a precise comparison with the common integral multiplier method in [Adkins, *Abelian varieties*, proof checks I.5–7](https://github.com/dannyadkins/vibemath/blob/main/notes/abelian-varieties/CHECKS.md#i-coleman-tate-and-freymazur). Here it is a **local self-endomorphism** test, not the conditional global uniformity theorem.

The integral commutant is the scalar ring \(\mathbb Z_p\); the finite commutant of \(E_q[p^k]\) equals
\[
\{(a,d)\in(\mathbb Z/p^k)^2:a-d\in p^{\max(0,k-c)}(\mathbb Z/p^k)\}.
\]
Indeed choose one \(g\) with cyclotomic character not equal to \(1\) mod \(p\). Its two distinct eigenvalues split the finite representation for this single element, so every equivariant endomorphism preserves the cyclotomic line. A prescribed pair \(a,d\) on the graded lines lifts to the extension exactly when \((a-d)\kappa(q)=0\). The lift is unique because \(\mu_{p^k}(\mathbb Q_p)=1\). The same reasoning integrally makes the commutant scalar since the Kummer class is nontorsion. The quotient of the finite commutant by reductions of scalars is cyclic of order \(p^{\min(k,c)}\); its exponent is sharp. Consequently **the least positive \(p\)-power multiplier working at every level is \(p^c\)**. On the entire blind family \(q_r\) it is \(1\), even as \(m\) grows without bound. A uniformly cheap lift of equivariant endomorphisms, alone, is not a bound on degeneration.

## Corpus and follow-on

The earlier [polarized full-coefficient reconstruction](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) reads the complete lattices; this gives two strictly smaller readouts for thickness over \(\mathbb Q_p\). [Adkins's method](https://github.com/dannyadkins/vibemath/blob/main/notes/abelian-varieties/CHECKS.md#i-coleman-tate-and-freymazur) uses a common saturated Hom lattice and trace denominator for all levels, not a denominator reoptimized at every level; the exact scalar defect above is the analogous distinction on one split Tate boundary. Archive transfers: [first-column Zeckendorf wrap](https://github.com/eliottcassidy2000/math/commit/e655a6867bc6ac66f9df8642d87906df2296c4da) separates knowing a cycle from orienting it; [exterior Golay parity](https://github.com/eliottcassidy2000/math/commit/37606d5caf9f6340fa0fa754ffeb4458e647631c) distinguishes two internally identical cards with a fixed outside probe; [disjoint knight staircases](https://github.com/eliottcassidy2000/math/commit/a1ce812017daab86f30bcfd4503938fb5c16451b) require the join span rather than checking its pieces, analogous here to combining content and marked slope instead of declaring either complete. Next test: several Kummer columns over a ramified base; identify exactly which marked minors are needed in addition to unramified fixed-point counts, first with two independent Tate periods.

## Concurrent Sidon guard: no local exclusion, even at all precisions in one fixed number field

[The concurrent marked-walk/Sidon card](https://github.com/eliottcassidy2000/abstract-structures/commit/4404337efa78d5faa4cff9b3335bf9093044a0d3) isolates the exact gcd-of-differences test behind [Adkins's conditional Sidon progression](https://raw.githubusercontent.com/dannyadkins/vibemath/main/notes/erdos-324/polynomial-sidon.tex). An exact negative control for that test: for any exponent \(k\ge2\) and any finite list of local congruences to \(1\) at rational primes, a single **degree-\(k\) real field** has a nontrivial primitive positive collision satisfying them at degree-one places above every prime on the list.

For each listed \(\ell\) choose depth \(N_\ell\ge2\) at least the requested one. Pick an auxiliary prime \(r\nmid k\) off the list. By CRT choose distinct positive integers \(a,b>1\), each \(1\bmod\ell^{N_\ell}\) at the listed primes, and \(a\equiv1+r,\ b\equiv0\bmod r^2\). Then \(D=a^k+b^k-1\equiv kr\bmod r^2\). The polynomial \(X^k-D\) is Eisenstein at \(r\). For the positive real root \(d\), we have \(d>\max(a,b)\); the primitive collision is \((a,b,1,d)\). At each listed prime \(D\in1+\ell^{N_\ell+v_\ell(k)}\mathbb Z_\ell\). The logarithm on the deeper units shows that the \(k\)-th power map from \(1+\ell^{N_\ell}\mathbb Z_\ell\) onto that group is bijective, even if \(\ell\mid k\). The resulting root provides an embedding \(\mathbb Q(d)\hookrightarrow\mathbb Q_\ell\), i.e. a degree-one completion with all four coordinates congruent to \(1\). This makes every finite collection of local guards compatible with a common global field of the same degree; it does **not** supply a rational collision. A proof excluding all rational collisions in one progression needs a genuinely global input, just as the scalar Witt spectrum in the tournament card cannot reconstruct the marked routes.
