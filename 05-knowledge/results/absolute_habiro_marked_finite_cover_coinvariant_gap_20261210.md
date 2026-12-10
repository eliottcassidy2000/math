# Finite covers create an invisible rational quotient on the marked ray axis

December 10, 2026. **Explicit curved model only.** The [strict-isomorphism Artin–Schreier–Witt calculation](https://github.com/eliottcassidy2000/math/commit/74014f18833026effd4535d31d541c1b6a383376) leaves a constant and a negative-axis ray group. Enlarging the relation to pullbacks along [strict prime-to-p monomial covers](https://github.com/eliottcassidy2000/math/commit/79a622e73468069ddd3a94c09f2d283a27425a25) gives *different* algebraic and separated coinvariants. This comparison does not assert effective descent along those covers, or identify the actual analytic Habiro chart.

## The result

Write \(M=\{n\ge1:p\nmid n\}\) and \(N=c_0(M,\mathbb Z_p)\), the families with finite support modulo every power of \(p\). Index a ray by \(n\) for the label \(t^{-(p-1)n}\). The cover \(t\mapsto t^D,\ u\mapsto u\) acts by \(T_D e_n=e_{Dn}\) when \(p\nmid D\), by monomial substitution in the Witt normal form. General strict étale triangular monomial covers add no relations on this quotient: they preserve both the transverse sector and the axis, act on the axis by this same shift, and their Teichmüller coefficients are trivial on the selected labels. They fix the separate constant register.

Let \(L=\sum_{q\ne p}(1-T_q)N\), an **algebraic sum** over primes, and \(\epsilon(f)=\sum_n f_n\). The sum converges by the \(c_0\) condition and takes every value. Then:
* With a finite set \(S\) of allowed prime degrees, the exact quotient is \(c_0(M_S,\mathbb Z_p)\), where \(M_S=\{n\in M:q\nmid n\text{ for all }q\in S\}\).
* For all prime degrees together, the algebraic axis quotient is \(\mathbb Z_p\oplus W\), where \(W=(\ker\epsilon)/L\) is uniquely \(p\)-divisible and has dimension \(2^{\aleph_0}\) over \(\mathbb Q_p\).
* At every finite Witt length \(r\), the axis quotient is exactly \(\mathbb Z/p^r\), by \(\epsilon\). Likewise the separated quotient and the inverse limit of finite-level quotients are both \(\mathbb Z_p\). The full quotients have in addition their unchanged constant coordinate. Invariants of the axis under even one nontrivial covering shift are zero.

Thus one alternative to carrying all ray coordinates is carrying **which prime degrees have already been imposed**. Every finite stage has an exact summation rule, and imposing infinitely many stages and reducing to finite precision do not commute with passing to the completed register.

## Exact finite-degree rule

For one prime \(q\), factor \(n=q^j u\) with \(u\in M_{\{q\}}\). Set
\[
 (\pi_q f)_u=\sum_{j\ge0}f_{q^ju}.
\]
It preserves \(c_0\): modulo every \(p^r\) there are only finitely many input exceptions anywhere. The map is split by the \(j=0\) axis and annihilates \(1-T_q\). Conversely for \(f\in\ker\pi_q\) set \(h_{q^ju}=\sum_{k\le j}f_{q^ku}=-\sum_{k>j}f_{q^ku}\). The backward expression preserves \(c_0\) uniformly: at a fixed precision only the finitely many exceptional input entries can give an exception, and each influences only finitely many \(j\). Then \((1-T_q)h=f\). The shift difference is injective by starting the recurrence at \(j=0\).

Primes in \(S\) can now be handled successively, since all other shifts commute with this fiber sum and induce their usual shifts on the remaining coordinates. Thus the kernel of \(\pi_S\), the sum along \(S\)-smooth multiples of a remaining index, is exactly \(\sum_{q\in S}(1-T_q)N\). This argument works unchanged for direct-sum coefficients modulo \(p^r\). It also shows that the Koszul complex of shift differences for any finite \(S\) has no positive homology: induct through the sequence, where the next difference is injective on the preceding quotient. Filtered unions are exact, so the infinite Koszul complex likewise has only its degree-zero algebraic quotient.

## The infinite gap

Products give no new relations, by \(1-T_{ab}=(1-T_a)+T_a(1-T_b)\). Therefore \(L=\bigcup_{S\ {\rm finite}}\ker\pi_S\), and \(N/L\) is the filtered colimit of the finite-stage torsion-free modules, hence torsion-free. At finite precision there are only finitely many nonzero coefficients, so some finite \(S\) contains all the prime factors of their indices. That stage sums the whole family into its total at 1. Integrally, every finitely supported family of total zero belongs to \(L\), and these are dense in \(\ker\epsilon\) (truncate and correct the total at 1). Thus \(\overline{L}=\ker\epsilon\). Every total-zero family is congruent modulo \(p\) to a finite-support total-zero family, giving \(W=pW\); torsion-freeness gives unique division. The vector \(e_1\) splits off the summation coordinate.

For the lower bound on dimension, enumerate the primes other than \(p\) as \(q_1,q_2,\ldots\). There is a continuum-size family of infinite almost-disjoint subsets \(E\) of the positive integers, by coding each binary path as its finite initial words. Define
\[
 f_E=\sum_{j\in E} p^j(e_{q_j}-e_1).
\]
These converge in \(N\), have total zero, and each finite nontrivial combination remains nonzero after every \(\pi_S\). In fact, for any summand with nonzero coefficient, infinitely many of its indices \(j\) lie outside the other chosen sets and correspond to primes outside \(S\); at each such \(q_j\) the projected coefficient is exactly its original nonzero value. Clear powers of \(p\) to do the argument for \(\mathbb Q_p\) coefficients. Since \(N\) is a set of cardinality at most the continuum, this proves the exact dimension.

A single witness \(\sum_{j\ge1}p^j(e_{q_j}-e_1)\) already separates the two quotient operations. It vanishes at every finite precision after applying finitely many degree relations, but *no one finite set* of degree relations kills its integral class. This is not a higher Koszul obstruction; it occurs in ordinary algebraic coinvariants before taking the closure.
