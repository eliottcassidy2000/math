# Slope bands classify the curved-model residue-duality defect

The [opposite-ray residue calculation](./fermat_curved_habiro_opposite_ray_residue_duality_20261211.md) showed that the natural pairing detects every nonzero class but misses continuous functionals on both sides. At fixed precision the missing functionals can be classified exactly. They live in intermediate **slope bands**, not on the two tails admitted by the curved model. Adjoining both complete opposite duals would destroy even the definition of the constant coefficient of a product.

Let \(A=\mathbf Z/p^N\), \(N\ge1\), and reduce the rank-two model's primitive modules and its continuous functionals to coefficients in \(A\). Write \(P_\pm\) for the allowed primitive modules at this precision. Regard the continuous dual of \(P_-\) as a family on **positive** addresses \(D_+\), and the continuous dual of \(P_+\) as a family on **negative** addresses \(D_-\), using reflection in the residue pairing. Thus \(P_\pm\subset D_\pm\). In the mixed-sign quadrant put both families on the same set
\[
 \Omega=\{(a,-b):a,b\ge1,\ (a,b)\not\equiv(0,0)\pmod p\}
\]
by reflection for negative families, and define \(s(a,b)=a/f(b)\). The outside axes and the same-sign quadrants give no cokernel. Let \(\Omega_j=\{v\in\Omega:2^j\le s(v)<2^{j+1}\}\) and \(W_j=A^{\Omega_j}/A^{(\Omega_j)}\), product modulo finite support. Then the exact additive defects are
\[
 D_+/P_+\ \cong\ \bigcup_{J\in\mathbf Z}\prod_{j\ge J}W_j,\qquad
 D_-/P_-\ \cong\ \bigcup_{J\in\mathbf Z}\prod_{j\le J}W_j ,
\]
as submodules of \(\prod_{j\in\mathbf Z}W_j\), extending by zero. In particular every fixed band contributes an independent full product-mod-finite module on both sides. This is a model calculation, not a duality statement on the actual analytic Habiro chart.

## Reading each support rule

For a positive address \((a,-b)\in\Omega\) the curved condition for membership in a cut is \(a-Cf(b)\ge M\). For its negative reflection the condition is \(-a+c f(b)\ge M\). The support of an allowed family may have only finitely many exceptions to each cut. By contrast, a dual family at this precision must be disjoint from **one** cut on the opposite side. This is the continuity criterion from the residue note: the quotient by a cut records the finite-support coefficients outside it, whose algebraic dual can have an arbitrary family of weights there.

Consequently the four restrictions on \(\Omega\) are:

* For \(P_+\), every region \(s\le C\) contains only finitely many support addresses. The additive offset \(M\) can be absorbed by increasing \(C\), since \(f(b)\ge f(1)>0\).
* For \(D_+\), the support has slope bounded below by some strictly positive constant. Indeed disjointness from a reflected cut gives \(s>c-M/f(b)\), so for \(b\) large the lower bound is \(c/2\); for bounded \(b\) the bound \(a\ge1\) suffices. Conversely a positive lower bound gives disjointness from a suitable reflected cut.
* For \(P_-\), each region \(s\ge c\) contains only finitely many support addresses. For the converse implication about cuts, use the condition with \(c/2\): for the other addresses the margin is at least \((c/2)f(b)\), which exceeds \(M\) except in finitely many candidate addresses with bounded \(b\) and bounded \(a/f(b)\).
* For \(D_-\), the support has bounded slope above. Disjointness from one positive cut gives \(s<C+M/f(b)\), hence the bound; conversely choose \(C\) larger than the upper bound.

Outside this mixed sector, the positive primitive addresses eventually lie inside every cut (each fixed cut excludes only finitely many of them there), and all their reflected negative addresses lie outside the cuts. Thus on these sectors \(D_+=P_+\) is the full product and \(D_-=P_-\) is finite support. This includes the coordinate axes.

The two slope-bounded dual spaces map onto the displayed one-sided products of \(W_j\) by restriction to each band. Restriction kills a dual family iff each band has finite support. Because the dual family's slopes are bounded on one side, this is exactly the stronger allowed support condition on the other side, by collecting finitely many bands. This proves both formulas. The argument works at each \(N\) and uses no infinite-precision interchange.

## Why both dual enlargements do not make a coefficient ring

Every band \(\Omega_j\) is infinite: take increasing \(b\) prime to \(p\) and pick an integer \(a\) in the interval \([2^jf(b),2^{j+1}f(b))\), which eventually has length exceeding one. Choose an infinite sequence of such addresses \(v_i\) and the two all-one families supported at \(v_i\) and \(-v_i\). They belong to the two continuous duals respectively. Their proposed constant product coefficient is \(\sum_i1\). This is not convergent even at precision \(p\): a family of summands in the discrete coefficient ring is summable only when all but finitely many are zero. Changing representatives by allowed families alters only finitely many entries in this band and cannot fix the obstruction. Thus the two proposed dual completions cannot both sit in a ring with the original coefficientwise convolution rule.

Ramanujan's fully marked clique shapes suggested retaining individual addresses inside a band rather than recording only a slope threshold. The resulting modules specify what extra data a comparison would have to supply; an additive perfect dual alone does not provide a compatible analytic multiplication.
