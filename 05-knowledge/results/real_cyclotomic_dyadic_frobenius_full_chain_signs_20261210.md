# Dyadic multichart Frobenius: two base signs are compulsory above level one
December 10, 2026. This extends both the [two-sign dyadic lift classification](cyclotomic_norm_glue_frobenius_lift_classification_20261210.md) and the [odd-prime predecessor theorem](real_cyclotomic_frobenius_predecessor_closed_charts_20261210.md), on **unscaled** trace charts.

Fix odd \(m\ge3\), and set \(A_I=\mathbb Z_2[t]/(\prod_{a\in I}f_{m2^a}(t))\) for a nonempty finite set of levels \(I\). Let \(s\) be the number of distinct irreducible factors of \(\overline f_m\). The complete list of those \(I\) admitting a lift of absolute Frobenius is:
* \(I=\{0\}\) or \(\{1\}\), with the unique lift \(t\mapsto t^2-2\) or \(t\mapsto -(t^2-2)\), respectively;
* \(I=\{0,1,\ldots,k\}\) with \(k\ge1\), with exactly \(2^s\) lifts, one independent sign per residual block.

For a full chain, writing \(\Psi=t^2-2\), the lifts are exactly \(t\mapsto(1-2e)\Psi\), where \(e\) runs over the idempotents of \(A_I\). The sign may vary across residual factors but **not across levels in one factor**. In particular \(\{m,4m\}\) and \(\{2m,4m\}\) both pass a normalization-only predecessor test yet fail to support any glued Frobenius lift.

## Ramification permits two base signs but no skipped higher level

The level \(a\) chart is the product of local rings of integers of its real trace field. This integral presentation works at 2 as well: the full cyclotomic integer algebra is the direct sum \(O_{\rm tr}\oplus \zeta O_{\rm tr}\) over \(O_{\rm tr}=\mathbb Z_2[\zeta+\zeta^{-1}]\), by \(\zeta^2-t\zeta+1=0\) and independence over the generic trace algebra. An inversion-invariant element \(a+\zeta b\) has \((\zeta-\zeta^{-1})b=0\); the multiplier is a generic nonzerodivisor, so \(b=0\). Thus \(O_{\rm tr}\) is the full invariant integer algebra. Its normalized ramification index is \(e_0=e_1=1\) and \(e_a=2^{a-1}\) for \(a\ge2\); inversion again acts nontrivially on the primitive \(m\)-part, so no inertia is lost by taking traces.

As in the odd-prime theorem, projecting an integral lift to a target field chooses one source field. The residue algebra of the image of \(t\) has nilradical index equal to the source ramification index, by saturation of the source ring inside the target modulo 2. In target level \(a\ge3\), matching \(\Psi\) modulo 2 therefore forces source level \(a-1\). At level \(a=2\) the source must be 0 or 1, and the same is true at levels 0 and 1. This rules out any skipped higher level but does not yet force both base signs.

## The missing carry forces the sign to be one choice for the whole block

Distinct cyclotomic traces that agree modulo 2 in a common target, not merely modulo its maximal ideal, must be opposites. To see this, choose inverse representatives so that the primitive \(m\)-parts of the two roots \(z,w\) agree (the equality of trace residues permits exactly that, up to inversion). In
\((z+z^{-1})-(w+w^{-1})=(z-w)(1-(zw)^{-1})\)
the second factor is a unit. If \(z/w\ne1\), the first has normalized valuation \(1/2^{j-1}\) for some \(j\ge1\), since the quotient is a primitive \(2^j\)-th root. This valuation is at least 1 exactly at \(j=1\), when \(w=-z\).

Thus every generic component of an actual lift agrees with either \(\Psi\) or \(-\Psi\), exactly. Its difference from \(\Psi\), divided by 2, must lie in \(A_I\). In the normalization that divided difference is either 0 or \(-\Psi\). Since the common residual trace is nonzero (a primitive odd-order root and its inverse cannot have zero sum in characteristic 2), those possibilities have different residues. Residues of a glued element must agree across all levels at the same residual root. Hence the sign is constant through the levels of each irreducible residual block.

If a higher level is present and only level 0 is available below it, the bottom level needs the plus sign and target level 2 the minus sign, impossible. If only level 1 is available, the bottom needs minus and level 2 plus. This proves necessity of the full initial interval. Conversely on a full interval either sign takes every trace to an available trace, including at the two base signs. The common residual irreducible blocks have idempotents in the complete finite ring \(A_I\) (lift the factor decomposition modulo 2); selecting a sign by such an idempotent gives the claimed integral map, with the right Frobenius reduction. This also proves the precise count.

The pairwise residue of the *divided difference* is therefore a genuine compatibility condition on Frobenius even when all target fields have a viable source. No global shtuka is asserted.
