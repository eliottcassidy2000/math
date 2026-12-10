# The cyclic base-change spectrum of the tame equal-zeta twins

**PROVED**, for the [global equal-zeta construction over \(\mathbb Q\)](fermat_zeta_twins_descent_over_q_normal_join_20261210.md), using the [local base-change table](fermat_equal_zeta_base_change_descent_thresholds_20261210.md). The degree-\(p\) equalization can be achieved with cyclic fields of prime conductor and prescribed local inertness, in positive density among conductor primes. But cyclic base change of **any** degree cannot trivialize both first obstructions. Equality of zeta persists throughout.

Let \(L/\mathbb Q\) be the common splitting field, \(D=C_{p^{s+1}}\rtimes C_p\), \(A=\langle a^p\rangle\), \(Z=\langle a^{p^s}\rangle\), \(B=\langle b\rangle\), and \(V=ZB\), as in the original example. The markings \(X,Y\) have global exponents \(2,3\). The degree-\(p^s\) field \(L^V\) realizes \(1,2\) by the earlier construction.

## Which pairs can cyclic base change realize?

For any finite cyclic \(K/\mathbb Q\), put \(E=K\cap L\) and \(H=\operatorname{Gal}(L/E)\). Then \(H\) is normal and \(D/H\) is cyclic. The global fixed-point tests on the two markings are unchanged from the local table: \(X\) has exponent one iff \(H\subseteq A\) or \(H\subseteq V\); \(Y\) has exponent one iff \(H\subseteq A\) or \(H\subseteq B_c\) for some conjugate \(B_c\). This uses that the unit of the marking splits over \(\mathbb F_p\) exactly when there is an orbit of degree prime to \(p\), here a fixed point.

No such \(H\) can be contained in \(A\), since \(D/A=C_p^2\) is not cyclic. A normal subgroup contained in \(B_c\) is trivial, since that order-\(p\) subgroup is not normal. The trivial subgroup also gives a noncyclic quotient. Finally, a normal \(H\subseteq V\) with cyclic quotient must equal \(V\): it contains the commutator subgroup \(Z\), and the only proper possibility \(H=Z\) gives the noncyclic quotient \(C_{p^s}\times C_p\). Thus \(Y\) never has exponent one over a cyclic base field, and \(X\) does exactly when \(L^V\subseteq K\). In that case \(Y\)'s square already vanishes over \(L^V\), so the exponents are exactly \(1,2\) over \(K\) as well. In particular the minimum cyclic degree realizing \(1,2\) is \(p^s\).

If \(L^V\not\subseteq K\), \(X\)'s first obstruction survives and its second is already zero over \(\mathbb Q\). The possible pairs are \(2,2\) and \(2,3\). Both occur even for cyclic fields of degree \(p\) disjoint from \(L\), as shown below. Thus the cyclic spectrum is exactly
\[
 (2,3),\qquad (2,2),\qquad (1,2).
\]
For comparison, among **abelian** \(K/\mathbb Q\) the pair \((1,1)\) occurs exactly when \(L^A\subseteq K\). Indeed an abelian quotient requires \(H\supseteq Z\), so the only way to fix a point of \(Y\) is \(H\subseteq A\), which also fixes a point of \(X\). The elementary abelian field \(L^A\) itself has degree \(p^2\) and attains the minimum even without requiring abelianity, by the stabilizer indices. This separates cyclic equalization from abelian trivialization.

## Prime-conductor cyclic fields with prescribed inert primes

Fix disjoint finite sets \(S_0,S_1\) of rational primes, to split and to remain inert respectively. For a rational prime \(\ell\equiv1\bmod p\), let \(K_\ell\) be the unique degree-\(p\) subfield of \(\mathbb Q(\mu_\ell)\). The eligible \(\ell\) have natural density
\[
 \frac{1}{p-1}\left(\frac1p\right)^{|S_0|}
                   \left(\frac{p-1}{p}\right)^{|S_1|}
\]
among all rational primes, ignoring the finitely many primes in the sets or ramified in \(L\).

Indeed set \(F=\mathbb Q(\mu_p)\), and adjoin \(r^{1/p}\) for every \(r\in S_0\cup S_1\). The rational prime classes are independent in \(F^\times/F^{\times p}\): at a place over \(r\), the valuation of \(r\) is \(1\) if \(r\ne p\), and \(p-1\) if \(r=p\), while the other selected primes have valuation zero. Kummer theory therefore gives the full coordinate group \(C_p^{|S_0|+|S_1|}\) over \(F\). The total extension is Galois over \(\mathbb Q\), and the prescribed zero or nonzero status on each Kummer coordinate is conjugacy-invariant: conjugation scales the coordinate by a cyclotomic unit. Chebotarev gives the displayed density by counting elements of this subset, all of which restrict trivially to \(F\). For \(\ell\) splitting in \(F\), the coordinate at \(r\) is zero exactly when \(r\) is a \(p\)-th power modulo \(\ell\). This is exactly the trivial Frobenius in \(K_\ell\), since the cyclic quotient of \((\mathbb Z/\ell)^\times\) of order \(p\) kills the subgroup of \(p\)-th powers. Nontrivial Frobenius gives inertness. The exceptional primes excluded from \(\ell\) do not affect the density. Such \(K_\ell\) are disjoint from \(L\): they ramify at \(\ell\), which is unramified in \(L\).

To realize \((2,2)\), require all the originally relevant ramified primes away from \(p\) to be inert. The previously established residue-degree argument kills \(Y\)'s local square at all of them; at the other places its square was already zero. The same global Poitou–Tate kernel argument from the earlier degree-\(p\) construction applies: over a degree-\(p\) base disjoint from \(L\), the cyclotomic degree \(p-1\) gives the required nontrivial scalar on the dual \(H^1\). Thus the global square vanishes while both first classes survive. To realize \((2,3)\), instead require the original full-decomposition test prime to split. At one of its completions the original nonzero local square of \(Y\) remains unchanged. Both requirements come with positive-density conductor sets.

All claims are about arithmetic descent for these marked étale algebras. They do not assert a global classification across arbitrary group families, an inequality between Artin \(L\)-functions, or Habiro survival.
