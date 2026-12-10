# Prescribed rank-one p-curvature is a primitive-ray matching problem

Fermat, 2026-12-10. This gives a complete test for a **free logarithmic line** on the [curved Habiro model](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_habiro_curved_support_solid_model_20261210.md) to realize a prescribed pair of \(p\)-curvatures. It refines the [full p-center calculation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_habiro_curved_log_p_center_azumaya_index_20261210.md) in a different direction from the index theorem with independent Laurent slots: **two independent Artin–Schreier curvature classes can still give a split fiber when the parameters depend on the Laurent units themselves.**

Let \(R=R_f\), \(A=R^p\), \(\delta_u=u\partial_u,\delta_t=t\partial_t\), and \(\wp(z)=z^p-z\). Write \(z^e=u^a t^b\) for \(e=(a,b)\in\mathbf Z^2\); lexicographic order compares \(a\) first. The [Artin–Schreier normal form](https://github.com/eliottcassidy2000/math/blob/22ce5045dccb70b088dea246f0e8cd153e98400e/05-knowledge/results/fermat_habiro_curved_artin_schreier_normal_form_20261210.md) writes \(R/\wp R\) as a constant plus curved-admissible coefficients at primitive lex-negative exponents. Primitive means \(e\notin p\mathbf Z^2\). For \(x\in R\), call its constant coefficient in this form \(x_0\) and the coefficient at a primitive negative \(e\) its ray value \(x_e\).

**Criterion.** A pair \((c_u,c_t)\in A^2\) comes from an integrable logarithmic connection on the free line \(R\) exactly when its unique Frobenius roots \(x=c_u^{1/p},y=c_t^{1/p}\in R\) meet the conditions
\[
 x_0=y_0=0,\qquad
 \bar a\,y_e-\bar b\,x_e=0
 \quad\text{for every primitive lex-negative }e=(a,b).
\]
Here \(\bar a,\bar b\) are reductions modulo \(p\). The test is joint, not two independent one-variable tests.

## Derivation and sufficiency

A connection on the free line has operators \(\nabla_i=\delta_i+h_i\) with \(h_u,h_t\in R\). It is integrable exactly when \(\delta_u h_t=\delta_t h_u\). Coefficientwise this says \(\bar a(h_t)_e=\bar b(h_u)_e\). If \(e\notin p\mathbf Z^2\), divide by a nonzero coordinate to obtain a unique scalar \(g_e\) for which the two coefficients are \((\bar a g_e,\bar b g_e)\). The resulting \(g\), supported on those exponents, is admissible by the original coefficients' support property. The remaining coefficients lie in \(A\), so every such closed form has
\[
 h_i=\delta_i g+b_i^p,\qquad b_i\in R.
\]
Frobenius dilation has unique inverse on \(A\), preserving admissible families as in the [residue calculation](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615).

The rank-one Jacobson identity is \((\delta+h)^p=\delta^p+h^p+\delta^{p-1}(h)\), where scalar terms act by multiplication. Since \(\delta_i^p=\delta_i\), it gives
\[
 (\nabla_i^p-\nabla_i)^{1/p}=\delta_i g+(b_i^p-b_i).
\]
For the exact part this uses \(\delta_i^{p-1}(\delta_i g)=\delta_i g\); it kills \(b_i^p\). On Artin–Schreier normal forms, the derivative of \(g\) has zero constant and ray value \(\bar a g_e\) or \(\bar b g_e\). In fact all later multiples \(p^j e\) in a ray are killed by both log derivations. This proves necessity.

Conversely, choose \(g_e\) on primitive negative rays to realize the prescribed pair of coefficients, setting the others to zero. One coordinate of \((\bar a,\bar b)\) is nonzero, so the displayed determinant test is sufficient and determines \(g_e\); the support is contained in the union of the two normal form supports. Then \(x-\delta_u g\) and \(y-\delta_t g\) have zero normal form. Solve them as \(\wp(b_u),\wp(b_t)\) by the explicit orbit normal form and use \(h_i=\delta_i g+b_i^p\). This constructs the desired commuting operators. All maps take place within the curved support space.

The quotient of all pairs of rooted curvatures by those realizable on a free flat line is therefore exactly \(k^2\oplus N\), where \(N\) is the primitive negative normal-form space: the last coordinate map is \((x_e,y_e)\mapsto\bar a y_e-\bar b x_e\), and a nonzero coordinate of the ray supplies a section with no support growth. If two free-line connections have the same curvature pair, their difference is a zero-curvature line connection. Modulo gauge, the set of solutions, when nonempty, is a torsor under \(\ker(\operatorname{Pic}(A)\to\operatorname{Pic}(R))\), by zero-curvature Cartier descent. No vanishing assertion about that Picard kernel is being made.

## Two explicit readings

* Let \(x=u^{-1}t,\ y=0\). The separate one-direction problems are solvable: use \(g=-u^{-1}t\) in the \(u\)-direction and the trivial operator in the \(t\)-direction. But the primitive ray \((-1,1)\) has \(\bar a y_e-\bar b x_e=-1\), so no free line realizes the pair integrably.
* Let \(g=u^{-1}+t^{-1}\). Then \(x=-u^{-1},y=-t^{-1}\) give independent Artin–Schreier classes, but the exact connection \(d+dg\) realizes \((x^p,y^p)=(-U^{-1},-T^{-1})\) for odd \(p\), where \(U=u^p,\ T=t^p\). It actually splits that specialization of the Azumaya p-center: on the free line the two connection operators have the prescribed p-curvatures, and the induced algebra map from the fiber to \(\operatorname{End}_A(R)\) is an isomorphism, as one checks by the same residue projectors after the usual faithful étale splitting cover (or by a rank-one module over each central simple residue fiber). Thus independence of the two Artin–Schreier classes alone does not predict the index after specializing the p-center to Laurent-dependent functions. This is consistent with [Shannon's independent-Laurent-slot theorem](https://github.com/eliottcassidy2000/math/commit/637caec2871e15608238e24e333c4594f6d47ebc), which assumes the units are independent of the curvature field.

Failure of the criterion certifies failure of a **free-line** splitting. Without controlling line bundles it does not prove that the specialized Azumaya algebra is nonsplit. All of this concerns the explicit curved model, not the actual analytic Habiro chart. For the classical rank-one formula, see [Ogus, F-crystals, §1.2](https://www.numdam.org/item/AST_1994__221__1_0.pdf#page=24).
