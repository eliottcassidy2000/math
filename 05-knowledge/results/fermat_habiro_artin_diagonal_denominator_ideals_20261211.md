# One diagonal idempotent tests the finite Habiro Artin comparison

The [finite-cover test](./fermat_habiro_tate_finite_cover_first_cohomology_test_20261211.md) made the remaining Tate obstruction a single deck weight. Here is an underived comparison that can be tested independently: rather than identifying the whole analytic cover, try to lift **one diagonal idempotent** through the degree-zero tensor-of-sections map. There is an exact ideal of denominators for that lift and a sharp uniform bound on it. This does not assert that the genuine Habiro comparison is surjective.

Use the cyclic Artin cover \(B=\bigoplus_{j\in\mathbf Z/d} L^j\), \(d=p-1\), in the analytic realization, or in any target satisfying the formal hypotheses of the previous note. Put \(S=\pi_0\operatorname{End}(1)\), \(E_j=\operatorname{Hom}(1,L^j)\), \(E=\bigoplus E_j\), and
\[
 I_j=\operatorname{im}(E_{-j}\otimes_S E_j\longrightarrow S).
\]
Here \(\operatorname{Hom}\) denotes degree-zero maps in the homotopy category. The multiplication pairings come from the multiplication on \(B\), and \(I_0=S,\ I_j=I_{-j}\). Use deck generator weight \(\omega\) as in the finite-cover note. The *underived* comparison is
\[
 \beta:E\otimes_S E\longrightarrow \operatorname{Map}(\Delta,E),\qquad
 x\otimes y\longmapsto (g\longmapsto x\,g(y)).
\]
This is the global-section comparison before admitting negative degrees in a derived tensor product. In particular its image is not defined by taking the image of an unspecified derived map on \(\pi_0\).

**Exact denominator theorem.** For the indicator \(\delta_e\) of the identity deck element, one has
\[
 \{a\in S:a\delta_e\in\operatorname{im}\beta\}
      =J:=\bigcap_{j\in\mathbf Z/d}I_j,\qquad
 I_1^{\lfloor d/2\rfloor}\subset J\subset I_1. \tag{1}
\]
The exponent is optimal even among finite separable cyclic covers in stable tensor models. In particular lifting \(\delta_e\) itself is equivalent to \(I_1=S\); it implies vanishing of every weight's first cohomology if the base first cohomology vanishes. Even a nonunit scalar lift can settle the target weight if multiplication by that scalar is injective on the obstruction module.

## The simultaneous deck readout

Project the target of \(\beta\) to internal weight zero in \(E\). For each \(j\) the pairs with \(y\) of weight \(j\) and \(x\) of weight \(-j\) give precisely the functions \(g\mapsto\omega(g)^j c\) with \(c\in I_j\), and only these pairs contribute. The Fourier expansion of \(a\delta_e\) has coefficient \(a/d\) in each deck weight. Therefore a lift is possible exactly when \(a\in I_j\) for every \(j\). These conditions construct a lift in internal weight zero, not just after projection. Deck translation and multiplication by \(E\) in the first factor then show that lifting \(\delta_e\) is also equivalent to surjectivity of \(\beta\). The separation between a first statistical barrier and a full observer in Lagrange's circulation model was the cue to test one explicit comparison element rather than assume that an available numerical estimate identifies the whole cover.

Multiplying contractions gives \(I_u I_v\subset I_{u+v}\) (reorder the factors into the corresponding two sections). Thus \(I_1^{\min(j,d-j)}\subset I_j\), yielding (1). Also at any prime \(\mathfrak q\subset S\), the set of \(j\) with \(I_j\not\subset\mathfrak q\) is a subgroup of \(\mathbf Z/d\): it contains zero, is closed under negatives, and nonvanishing contractions multiply. So even the failure sets of the individual weights cannot be chosen independently.

If \(I_1=S\), express 1 as a sum of contractions; the sections and dual sections exhibit \(L\) as a direct summand of finitely many copies of the unit. The same holds for all powers by (1). More weakly, for any \(a\in I_j\), multiplication by \(a\) on \(\operatorname{Hom}(1,L^j[1])\) factors termwise through \(\operatorname{Hom}(1,1[1])\): apply the dual section first, then the section shifted by one. If the latter group vanishes, \(I_j\) annihilates the obstruction module. In particular a non-zero-divisor on this module lying in \(I_1\) suffices; no globally invertible Tate section is required for this route.

## A sharp family

Take \(S=k[t]\) and consider
\[
 T=S[t z,t z^{-1}]\subset S[z,z^{-1}]/(z^d-1),
\]
graded by \(\deg z=1,\deg t=0\). Its \(j\)-th weight is \(t^{\min(j,d-j)}S z^j\): generators yield the shortest positive or negative word for each residue, and every word has length at least that minimum. Hence \(I_j=(t^{2\min(j,d-j)})\), \(I_1=(t^2)\), and \(J=(t^{2\lfloor d/2\rfloor})\). No smaller uniform power of \(I_1\) works.

To see this in a stable tensor model, let \(\Delta\) act on \(T\) through the grading and take \(T\)-modules with semilinear action as in the [square-zero countermodel](./fermat_habiro_tate_finite_cover_first_cohomology_test_20261211.md). Realize the regular function algebra by extension of scalars. Its degree-zero sections identify with \(T\): a \(T\)-valued equivariant function on the regular orbit is determined by its value at the identity, and the deck weight agrees up to the same inversion convention. The scalar sections of the unit are \(S\). Thus the above ideals are realized by an actual formal finite Artin cover, not just by a graded algebra written in isolation.

For the Habiro category of [Scholze, *Gestalten*, §13](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), the theorem is a criterion on the realized cover itself; it does not substitute the étale algebra of a cyclotomic integer ring or use an ordinary-perfect identification for all analytic dualizables. The unresolved input is whether its pairing ideal contains a usable scalar and whether the actual weight-one obstruction has scalar torsion. Full degree-zero surjectivity would be sufficient but is not necessary for mere vanishing.
