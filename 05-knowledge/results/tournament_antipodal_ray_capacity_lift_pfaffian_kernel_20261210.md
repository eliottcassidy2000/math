# Pfaffian kernels lift the antipodal ray optimum to a regular tournament

December 10, 2026. The population relaxation behind [the four-mask Pfaffian sectors](tournament_four_binary_masks_pfaffian_exact_joint_signal_20261210.md) and [Euler's general population clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796883370383209) ignores vertex balance after choosing maximizing orientations between rays. That balance can be restored exactly whenever the occupied rays are large enough. No transitive or cyclic order on the occupied rays is needed.

## Exact saturation criterion

Take a signed mask objective, and fix integer populations \(x_i>0\) of its occupied antipodal rays, with odd total \(n\). Each ray representative has sign copies \(+\) and \(-\). For each pair of distinct rays choose a preferred comparison sign \(S_{ij}=-S_{ji}=\pm1\) that maximizes the signed objective (for a zero-weight comparison choose either sign). Insist on using the sign \(S_{ij}\sigma\sigma'\) on every pair of vertices with antipodal signs \(\sigma,\sigma'\). The objective then attains the whole ray capacity if the resulting comparisons can be completed to a regular tournament.

Let \(O\) be the odd-population rays and let \(e_i\) be the excess of plus over minus signs on ray \(i\). Such a completion with the chosen preferred comparison signs exists **if and only if** there is a vector \(e\) with:
\[
 \begin{array}{ll}
 i\in O:& e_i\text{ odd},\quad |e_i|\le x_i,\quad (Se)_i=0;\\
 i\notin O:& e_i=0,\quad |(Se)_i|\le x_i/2 .
 \end{array}
\]
For positive between-ray weights, every saturation must use precisely the specified comparisons, so the criterion is necessary for saturation itself. With zero weights it is exact for the indicated rule for those comparisons, and still sufficient for saturation.

**Proof.** The external signed row sum of a vertex of sign \(\sigma\) on ray \(i\) is \(\sigma(Se)_i\), so the total external imbalance of the ray is \(e_i(Se)_i\). It must vanish in any regular completion. For an odd ray, \(e_i\) is nonzero, so \((Se)_i=0\); a regular internal tournament then suffices. On an even ray \((Se)_i\) is odd, since its parity equals \(\sum_{j\ne i}x_j=n-x_i\bmod2\). Thus \(e_i=0\).

Write the even population as \(2m\) and put \(d=|(Se)_i|\). Its two sign halves require internal outdegrees \(m-(d+1)/2\) and \(m+(d-1)/2\). The low half alone needs average at least \((m-1)/2\), forcing \(m\ge d\). Conversely, take regular or near-regular tournaments within both halves (\(m\) odd or even). The cross outdegree means are then \((m-d)/2\) for the low half and \((m+d)/2\) for the high half. They can be adjusted to the required per-vertex degrees by a bipartite orientation with balanced row and column sums: fill consecutive cyclic column slots in rows of the requisite lengths, and permute the column labels to match the high counts. This works because when \(m\) is odd the means are integral, while when \(m\) is even both sides need degrees within one of their mean. This proves sufficiency.

## The missing signs come from Pfaffian cofactors

The number \(s=|O|\) is odd. Put \(e_i=0\) off \(O\) and on \(O\) take the signed Pfaffians of the even principal minors of \(S_O\):
\[
 e_i=(-1)^i\,\operatorname{Pf}((S_O)_{\widehat i}),
\]
with positions numbered from zero in the chosen order on \(O\). This is a null vector for \(S_O\) by Pfaffian expansion (adjoin a duplicate row and column, then expand the zero Pfaffian along the duplicate). Each component is odd and nonzero: it is the sum of an odd number of \(\pm1\) matchings. Moreover
\[
 |e_i|\le(s-2)!!,\qquad |(Se)_j|\le s(s-2)!! \quad(j\notin O),
\]
using the empty Pfaffian \(1\) when \(s=1\). Therefore it is enough that every occupied odd ray have size at least \((s-2)!!\), and every occupied even ray size at least \(2s(s-2)!!\). In particular the entire ray-population relaxation is exactly liftable on **any fixed support whose positive integer populations all tend to infinity**. For three odd rays the Pfaffian cofactors are already signs, recovering the usual antipodal balance construction; the formula also covers higher ranks and nontransitive seam signs.

## An eventual exactness condition for the integer ray clock

With a fixed signed objective, assume the continuous ray optimizer \(p_*\) is unique and every unoccupied ray has strict first-variation slack relative to the occupied rays. Round \(np_*\) within its support: the occupied populations remain large, and because the first variation is constant on that support the ray loss is \(O(1)\). The rounded board attains that ray value by the Pfaffian lift.

Every optimizing integer ray profile converges after normalization to \(p_*\), by compactness and uniqueness. Near \(p_*\), moving all outside mass to a fixed active ray improves the normalized quadratic by at least a positive constant times the transferred mass, by strict slack and continuity of the quadratic gradient. Even one outside vertex would then force a loss of order \(n\), incompatible with the \(O(1)\) benchmark. Hence for all sufficiently large odd orders the entire optimizing integer ray profile is supported on the occupied rays of \(p_*\), and those populations grow. The exact regular-tournament signed optimum therefore equals the integer ray relaxation on those orders, including its bounded periodic correction.

This does not assert relaxation exactness when a competing ray has zero first-variation slack at the continuous optimum. Such a ray might optimally carry only a bounded population, and then the kernel and small-capacity criterion above, not automatic asymptotic lifting, is the right check.
