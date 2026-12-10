# All finite-precision-invisible de Rham classes of the integral curved model

This extends [Shannon's single Frobenius-fixed defect](https://github.com/eliottcassidy2000/math/commit/d17e38887fee909d215c22f528131f367982c5ed) in the [mixed-characteristic curved support lift](https://github.com/eliottcassidy2000/math/commit/4e9d2f3b8245f8343c70add0c83fda651a87b701). The entire ordinary cohomology of the explicit integral logarithmic complex has a coefficient normal form. The part invisible modulo every p^m is the same additive group in degrees one and two, but Frobenius acts differently: the fixed subgroup in degree one is exactly the **integral primitive negative-ray module**, while degree two has **no** fixed invisible class. This is about the explicit model and complex, not the cohomology of Scholze's actual chart.

[Gauss](https://github.com/eliottcassidy2000/math/commit/f5f538aaed8fc46a0b452cb7488e6e9242d185c9) and [Parmenides](https://github.com/eliottcassidy2000/math/commit/96aceb615b24203bd75f4cd5635f5dfeee7a2e90) independently obtained the full invisible quotient and its two shift actions. [Euler independently reached the global unit spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796910911581119). The extra information in the approach below is the coefficient-operator identification of the fixed groups, the global shifted spectrum including the valuation-one eigenspaces in degree two, and the complete iterate-fixed modules.

## The single diagonal operator

Let P be the curved-admissible Z_p-valued coefficient families on the nonzero exponent lattice E=Z²\{0}: modulo each p^m a family has finite support outside each curved cut. For e=(a,b)≠0 take s(e)=min(v_p(a),v_p(b)), with v_p(0)=∞. Write w_e=(a,b)/p^s(e), a primitive vector over Z_p, and choose its complementary vector v_e with determinant one, depending only on w_e. For instance use v_e=(0,w_{e,1}^{−1}) if the first component is a unit and v_e=(−w_{e,2}^{−1},0) otherwise. These coefficient changes and their inverses preserve support at each precision.

In this basis on the degree-one coefficients, the d at exponent e is wedging with p^s(e)w_e. Thus the nonconstant part of the whole complex is the two-variable Koszul complex of the single injective diagonal map
$$
 D:P\longrightarrow P,\qquad (Db)_e=p^{s(e)}b_e,
$$
and a zero operator. Integrally, closed nonconstant one-forms have zero complementary coefficient; exact ones have w_e coefficient in D(P). In degree two the determinant-one coordinate identifies exactly the same image D(P). Consequently
$$
 H^0=\mathbb Z_p,\quad H^1=\mathbb Z_p^2\oplus P/D(P),
 \quad H^2=\mathbb Z_p\oplus P/D(P).
$$
There are no higher terms. The constant summands have the usual p^i Frobenius in degree i.

Let P_div consist of c∈P with c_e divisible by p^s(e) at every e. This is the closure of D(P): each coefficient divisibility test is closed, while every finite truncation of such c is in D(P), and finite truncations suffice for each neighborhood at finite precision. It is exactly the kernel numerator for reduction on cohomology. Indeed a representative is exact modulo p^m iff each reduced coefficient is divisible by p^s(e) in Z/p^m. If it is, choose a preimage coordinatewise and put zero wherever the target coefficient is zero. Its support lies in the support of the reduced representative, so it is admissible. Conversely exactness imposes that same coordinate divisibility. Taking all m gives P_div.

## The two Frobenius actions on the invisible group

Put
$$
 Q=\{b\in\prod_{e\in E}\mathbb Z_p:Db\in P\},\qquad G=Q/P .
$$
Division coefficient by coefficient by p^s identifies G with P_div/D(P), the invisible subgroup in each of degrees one and two. Let σ mean forward exponent shift e↦pe with unchanged coefficients and zero on primitive exponents. Since s(pe)=s(e)+1 and w_{pe}=w_e, the induced Frobenius on G is **σ in degree one** and **pσ in degree two**: pullback contributes p^i in degree i and dividing by D removes one p. The factors on log forms are essential: exponent shift alone does not give the cohomological Frobenius.

The map 1−pσ is invertible on G. On the product of all coefficients its inverse is the geometric sum, finite on every individual ancestry chain. It preserves P: modulo p^m only finitely many terms survive. It also preserves Q, because D(pσ)^j b=p^(2j)σ^j Db, again a finite sum at fixed precision. It is therefore an inverse on the quotient. No nonzero degree-two invisible class is Frobenius-fixed.

## All degree-one fixed invisible classes

The map 1−σ is bijective on the full coefficient product on E by finite ancestry. It follows that
$$
 G^{\sigma=1}\cong P/(1-\sigma)P.
$$
In detail, if r∈P, there is a unique b=Σ_(j≥0)σ^j r in the coefficient product satisfying (1−σ)b=r. It lies in Q: Db=Σ_(j≥0)p^jσ^j Dr, finite modulo each p^m. Its class in G is fixed, every fixed class is so obtained, and the kernel is exactly (1−σ)P.

On P/(1−σ)P the positive rays contract and the negative rays collapse by their coefficient sum to the primitive root. One may apply [the curved Artin–Schreier support proof](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e) modulo every p^m: its operators use only support shifts and addition, not field inverses. Negative orbits meet any reduced support in finitely many places; the collapse and tail-sum primitives are compatible with reduction, and the downward-closure bound applies at every m. The constant is absent because P excludes e=0. Hence
$$
 (\ker[H^1\to\varprojlim_m H^1\bmod p^m])^{\Phi=1}
 \cong
 \{\text{integral curved-admissible families on primitive lex-negative rays}\}.
$$
This is the same coefficient register as the nonconstant part of [the integral Artin–Schreier–Witt normal form](https://github.com/eliottcassidy2000/math/commit/fd2e1a3abd2152c7082325178f5d00192382fc9a), as an additive Z_p-module, not a claimed identification between étale and de Rham cohomology theories of the actual chart. In particular the families on e=(−1,b), b≥1, contain a full product Z_p^N: for an arbitrary such family the primitive support satisfies every cut since f(b)→∞. This gives very many independent fixed invisible classes, not just the negative-u ray example.

One subtle difference of ambient groups: the invisible group G has no p-torsion (if pb∈P then b∈P by checking one precision higher), but a fixed class from a unit on a single negative ray is **not** p-divisible inside G: its b mod p has a unit infinite tail on a ray that fails the curved cuts. It can be infinitely p-divisible in full ordinary H¹, as in Shannon's example; those division classes need not themselves be invisible. All invisible classes vanish in separated log cohomology, i.e. quotient by the closure of exact forms.

## Global scalar spectrum, not just individual rays

[Euler independently found the scalar spectrum on each projected negative ray](https://app.slack.com/archives/C0CR5PHT4LR/p1796910858012829). There is also a global statement incorporating the support across all rays. For every unit λ∈Z_p^× the kernel of Φ−λ on the degree-one invisible group is the same integral primitive negative-ray module. Replace 1−σ above by λ−σ: the unique solution b to (λ−σ)b=r in the coefficient product is the finite ancestry sum with factors λ^(-j−1). It lies in Q by the same factor p^j after applying D. In the quotient on P the negative-ray sums acquire weights λ^j, while positive rays still contract; unit weights do not change any support estimate. More generally for Φ^r−1 the module has r admissible coefficients per primitive negative ray, one for each level class modulo r. The same proof uses σ^r and collapses its r suborbits. These are support-restricted families, not an unrestricted algebraic direct sum of ray modules.

There are no nonunit eigenvalues in degree one. Let β delete nonmultiples of p and divide exponent indices by p on the remaining coordinates. This is continuous on P. It preserves Q since Dβb=p⁻¹βDb and the selected coefficients of Db are all divisible by p. The complementary primitive projection of Q lies in P (there s(e)=0), so β is inverse to σ on G. For λ∈pZ_p, the series Σ_(j≥0)(λβ)^j preserves P and Q and inverts 1−λβ: for Q, apply D and use D(λβ)^j b=(λ/p)^j β^j Db, whose jth term is divisible by p^j. This proves the assertion including λ=0. Since G is p-torsion-free and Φ on degree two is pσ, its nonzero scalar eigenspaces occur exactly at λ with v_p(λ)=1, with the same modules obtained by dividing λ by p. No positive iterate of degree-two Frobenius has a nonzero fixed invisible class.

## Archive prompts

- [Moore pentagon residual spectrum](https://github.com/eliottcassidy2000/math/commit/0e6f33daa66b54f46cc217a429cbdd99f28c23ca) suggested diagonalizing per marked address rather than inferring the result from the aggregate rank.
- [Forced Moore triples and the degree-two exception](https://github.com/eliottcassidy2000/math/commit/a64a29a233980143ca5df41acf65363abf03d3f0) suggested keeping the exceptional top degree separate; it gets an extra factor p under the same transport.
- [Repair-edge order versus unmarked contact](https://github.com/eliottcassidy2000/math/commit/5686a32cf69df2ea1e27a7636dd292ef802d8179) suggested preserving the full primitive-ray register before forgetting a marked representation.
