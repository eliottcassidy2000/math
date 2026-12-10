# Full marked-cover homology retains the inert-dilation directions

2026-12-10. [Euler's regular-sequence calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796911532039229) computes derived coinvariants for the **active odd t-dilations** of the dyadic axis. That submonoid is important, but it is not the entire strict-cover monoid. Keeping the inert directions gives a split derived contribution in every positive homological degree. This is for the explicit linear Artin–Schreier register of the mixed curved model.

Let p=2, so there are no nontrivial Teichmüller factors. The strict-cover monoid consists of triangular exponent matrices \(M(A,B,D)\) with diagonals A,D>0 and shear entry B integral. The projection \(\pi:M(A,B,D)\mapsto(A,D)\) is a monoid homomorphism to the diagonal monoid \(D_0=\mathbb N_{>0}^{\times}\times\mathbb N_{>0}^{\times}\), split by B=0. The negative t-axis module \(C=c_0(\{\text{positive odd integers}\},\mathbb Z_2)\) is an invariant direct summand of the full register: projection away from negative-u and constant sectors commutes with every cover. On C the action factors through \(\pi\). The u-dilation A acts trivially, and so does the factor 2 of D (removed by 2-primitive reduction). The remaining odd prime factors of D act by their shifts of indices.

**Derived calculation.** Put Q for the underived quotient by the active odd t-dilations, as in [the marked-cover calculation](marked_habiro_all_chart_endomorphism_coinvariants_20261210.md), and
\[
 L=\bigoplus_{\ell\ \mathrm{prime}}\mathbb Z_2 e_{\ell,u}
                             \;\oplus\; \mathbb Z_2 e_{2,t}.
\]
Then the diagonal monoid homology with coefficients C is
\[
                      H_j(D_0,C)=Q\otimes_{\mathbb Z_2}\bigwedge^j L
                      \qquad(j\ge0).
\]
Every displayed group is a split summand in the homology for the *full* strict-cover monoid acting on the full register. In particular the continuum-dimensional \(\mathbb Q_2\)-kernel in Q appears also in positive degrees for the full monoid. This is not in conflict with its being wholly degree zero for the active t-submonoid.

To prove the formula, at a finite set of diagonal prime generators resolve the augmentation by the Koszul complex for generator minus identity over the polynomial monoid algebra. On C every inert generator gives the zero Koszul differential, hence only an exterior factor. The active odd t-primes give a regular sequence of shift-minus-identity operators: each single map is injective and its cokernel strips that prime from the index by fiber sums; the same description and injectivity hold after stripping any earlier distinct primes. The fiber tail sum proving exactness preserves c_0 at every precision. The active Koszul complex thus has homology only in degree zero. Taking the filtered colimit over finite sets, equivalently using the infinite standard Koszul resolution formed by finite exterior words, gives Q tensored with the claimed exterior factors (filtered colimits are exact, and each exterior factor is free). For the full-monoid assertion use the usual monoid bar complexes. The monoid section and projection give inverse-composite chain maps on axis coefficients because the action factors through the projection. Finally the invariant coefficient summand C itself has a projection retraction, so the diagonal homology splits inside the full result twice. No assertion is made that these split summands exhaust full-monoid homology.

The extra \(\mathbb Q_2\)-contribution becomes zero under derived 2-completion, in every degree in this retract, not just degree zero: its direct sum with the exterior basis is uniquely 2-divisible and torsion-free. The inert exterior factors of the integral augmentation line, in contrast, remain visible already modulo 2. This distinguishes the arithmetic active covers from the bookkeeping of all allowed chart maps.
