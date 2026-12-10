# A zeta-identical Artin pair with different descent exponents

December 10, 2026. There are two explicit finite étale \(\mathbb Q\)-algebras with identical zeta functions and identical marked restriction to every cyclic subgroup, but with distinct modulo-\(\ell\) arithmetic descent exponents. Unlike the [scalar-blind Heisenberg twins](fermat_absolute_shtuka_nonabelian_scalar_blind_twins_20261210.md), these come from a single elementary abelian Galois group. This is an arithmetic-source statement; transport of the nonzero obstruction to the unrefined analytic chart is not asserted.

## The rational and cyclic comparison

Let \(L/\mathbb Q\) have group \(P=(\mathbb F_\ell)^r\), \(\ell\) odd, \(r\ge2\). Put \(h=(\ell^{r-1}-1)/(\ell-1)\). Consider the marked finite \(P\)-sets
\[
 U=P/\{0\}\ \sqcup\ (\ell h)\{*\},\qquad
 W=\coprod_{H\text{ hyperplane of }P}P/H .
\]
They have precisely the same permutation character. At the identity both cardinalities are \(\ell(\ell^r-1)/(\ell-1)\). At a nonzero \(g\), exactly \(h\) hyperplanes contain \(g\), with each contributing \(\ell\) fixed points; on \(U\) just the \(\ell h\) fixed points contribute. In particular every restriction to a cyclic subgroup is isomorphic **as an action on a set**: an action of order \(\ell\) is determined by its total size and number of fixed points. Rational permutation representations are isomorphic by the character equality.

The corresponding finite étale algebras are \(L\times\mathbb Q^{\ell h}\) and \(\prod_H L^H\). Their zeta functions, including ramified Artin local factors, agree, by the usual Artin formalism for a permutation representation. For \(r=2,\ell=3\) the identity is
\[
 \zeta_L(s)\zeta_{\mathbb Q}(s)^3
 =\prod_{K\subset L,\ [K:\mathbb Q]=3}\zeta_K(s).
\]
This equality is not being inferred just from agreement on a finite prime window.

## Arithmetic exponents

For a finite marked set \(S\), set \(A_S=\mathbb F_\ell^S\) and \(J_S=\operatorname{fib}(\mathbb F_\ell\to A_S)\). Its descent exponent is the least positive \(n\) for which the tensor power of \(J_S\to\mathbb F_\ell\) is zero on the arithmetic source. A fixed point of \(U\) splits the unit by evaluation, so \(U\) has exponent one. The unit of \(W\) cannot split globally: each orbit has size \(\ell\), and every invariant functional has the form of a sum of orbit-wise summations, each killing the constant vector.

If every local decomposition group has proper image in \(P\), then \(W\) has a point fixed by that local image: include its containing hyperplane. Consequently the local obstruction vanishes already in degree one, and the global second tensor obstruction vanishes by the [local–global injectivity for finite coefficients inflated from odd-primary groups](fermat_absolute_shtuka_joint_carrier_arithmetic_local_duality_20261210.md). It applies to the dual of \((A_W/\mathbb F_\ell)^{\otimes2}\), irrespective of transitivity of \(W\). Hence the exponent of \(W\) is exactly two. For \(r\ge3\) the hypothesis is automatic: a finite elementary abelian odd-primary quotient of the Galois group of \(\mathbb Q_q\) has rank at most two by local reciprocity and the elementary structure of \(\mathbb Q_q^\times\); infinity contributes no odd part.

For an explicit rank-two example choose the compositum of the cubic subfields of cyclotomic conductors 73 and 103. They are mutually split at the other ramified prime, and split at 3, by the [existing exact modular table](fermat_absolute_shtuka_habiro_split_chart_control_20261210.md). So the local images are cyclic. Thus the pair above has arithmetic exponents one and two, while the regular marking of this very same compositum has [exponent three](absolute_shtuka_habiro_artin_threefold_nilpotence_20261210.md). Pullback preserves the upper bounds but can lower the exponent of \(W\); the pair is a sharp test for faithfulness on an actual analytic chart, not proof of that faithfulness.

The information that disappears is a **common** fixed point. Every single cyclic probe agrees even in characteristic \(\ell\), including the marked unit. The full joint arithmetic comparison can nevertheless distinguish the two, and no list of Artin Euler factors of these rational permutation representations can substitute for it.
