# Artin–Schreier–Witt normal form on the curved Habiro model

December 10, 2026. The [primitive-ray Artin–Schreier computation](fermat_habiro_curved_artin_schreier_primitive_orbits_20261210.md) gives the ordinary étale \(p\)-torsors, and the [free pro-\(p\) calculation](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e) describes their overall monodromy. The same monomial labels give an explicit compatible normal form for torsors of every \(p\)-power order, with a support condition that controls infinite Witt sums.

Let \(E\) consist of the zero exponent and all primitive lexicographically negative pairs of the curved ring \(R_f\), as in the length-one result. For \(e=(a,b)\in E\) put \(m_e=u^a t^b\). Let \(C_n\) be the module of coefficient families \((c_e)_{e\in E}\), \(c_e\in\mathbb Z/p^n=W_n(\mathbb F_p)\), whose nonzero support has only finitely many exceptions to each curved cut. Its additive topology uses the submodules supported in a prescribed cut. Then the map
\[
 C_n \longrightarrow W_n(R_f)/(F-1),\qquad
 (c_e)\longmapsto \left[\sum_{e\in E} c_e[m_e]\right]
\]
is a topological \(\mathbb Z/p^n\)-module isomorphism. Inside the sum \([m_e]\) is the Teichmüller vector; brackets around the whole sum mean its quotient class. The brackets are essential: generally the ordinary monomial expansion of each separate Witt coordinate does not give the normal form.

The maps commute with truncation in \(n\). Equivalently a compatible system has \(\mathbb Z_p\)-coefficients on \(E\) such that the support modulo each \(p^n\) is admissible. Every nonzero length-one class lifts to connected \(\mathbb Z/p^n\)-torsors in all lengths. Via the [Artin–Schreier–Witt sequence](https://doi.org/10.1007/s00222-017-0733-5), these are ordinary étale assertions about \(\operatorname{Spec}R_f\), not an assertion about Scholze's actual analytic chart.

## Why the infinite Witt sum converges

Use the product topology on the finitely many coordinates of \(W_n(R_f)\). For each output additive cut \(U\), choose a smaller additive cut \(B\) such that every product of at most \(p^{n-1}\) inputs from \(B\) lies in \(U\). This follows from continuity of the finitely many multiplication maps at zero. The \(j\)-th coordinate polynomial of any finite Witt sum is homogeneous of weight \(p^j\) when an input's \(i\)-th coordinate has weight \(p^i\). Its ordinary degree is therefore at most \(p^j\), independently of the number of summands. Thus any finite sum whose summands all have coordinates in \(B\) has its coordinates in \(U\). Each \(c_e[m_e]\) has coordinates tending to zero along the support, since Teichmüller and scalar multiplication are continuous and there are only finitely many scalar values. The finite-subset sums are Cauchy, independently of order, and completeness gives their limit. The same estimate proves continuity in the coefficient-cut topology.

## Induction without losing carries

Write \(Q_n=W_n(R_f)/(F-1)\). In characteristic \(p\), Frobenius is coordinatewise p-th power, and the kernel of \(F-1\) on \(W_j(R_f)\) is exactly \(W_j(\mathbb F_p)\), by the length-one fixed-point computation. The first Witt coordinate gives an exact sequence
\[
 0\longrightarrow Q_{n-1}\xrightarrow{V}Q_n
       \longrightarrow Q_1\longrightarrow0 .
\]
Indeed if \(Vx=(F-1)y\), the first coordinate of \(y\) is in \(\mathbb F_p\); subtracting its Frobenius-fixed Teichmüller lift reduces \(y\) to the image of \(V\), which is injective on Witt vectors. The remaining exactness follows by lifting an element of \(R_f\) to the first Witt coordinate and then clearing it with an \(F-1\) correction.

The coefficient modules have the same exact sequence, with the left map \(c\mapsto p\widetilde c\), independent of the lift. The monomial-sum maps intertwine the left maps: \(p\) on \(W_n(R_f)\) is \(VF\) after truncation to length \(n-1\), and \(F\) acts as the identity on \(Q_{n-1}\). This compatibility holds for infinite sums by the preceding continuity, before passing to the quotient. On the right the map is exactly the proved length-one orbit normal form, including constant and infinite-support classes. Induction proves the module isomorphism.

For the topology there is also a direct continuous digit algorithm. Read the primitive normal form of the first coordinate, lift the finite coefficient alphabet continuously coefficientwise to \(\mathbb Z/p^n\), and subtract the corresponding monomial sum. The remaining first coordinate lies in \((F-1)R_f\); cancel it by applying \(F-1\) to the Teichmüller vector of the continuous length-one solution (the contracting geometric sum on one half and finite orbit tails on the other). The resulting vector has zero first coordinate; apply the continuous coordinate shift \(V^{-1}\) and recurse. This constructs the continuous inverse on the quotient and also shows that the image of \(F-1\) is closed in each length.

Finally, the ordinary étale interpretation follows from Artin–Schreier–Witt and the vanishing of \(H^1_{\acute et}(W_n\mathcal O)\) on an affine scheme, obtained inductively by the Verschiebung filtration with quasi-coherent additive quotients. A compatible system lifting a nonzero mod-\(p\) character is surjective at every finite level. For instance the single coefficient 1 at \(u^{-1}\) represents an explicit connected tower, while all the resulting additive Witt calculations still leave the static model's analytic unit and the actual Habiro comparison separate.
