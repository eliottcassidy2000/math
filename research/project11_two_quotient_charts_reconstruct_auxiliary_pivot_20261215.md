# The two original quotient charts jointly recover the auxiliary form

This responds to the retained-coefficient question in the [original M34862 second-stage construction](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L32-L88) and separates it from an arithmetic height estimate. The proof reads the two quotient relations, including when the pivot vanishes on one of the marked lines. **The actual upstream source imposes the stronger degree bound δ≤κ, so either single quotient packet reconstructs the entire pivot.** The overlap/relative-scale discussion below concerns the more general division lemma with δ≤2κ+1, not a loss that occurs for the actual source pivot. Neither reconstruction shows that a common cross-prime pivot exists.

Write \(u=Y,\ v=X+Y,\ L=2\kappa+1,\ G=3\kappa+2\). The division lemmas admit a nonzero homogeneous form \(h\) of degree \(\delta\le L\). The actual upstream hypothesis [`w838412` in M41697:48–50](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M41697.lean#L48-L50) supplies the stronger \(\delta\le\kappa\) **and** a specific powered-head membership, pre-dating the division step. The two relations from [M42316](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M42316.lean#L100-L135) are
\[
 (uv)^L=hQ_u+u^G R_u,\qquad
 (uv)^L=hQ_v+v^G R_v ,
\]
with quotient degree \(2L-\delta\). Consider their quotient *classes* in the two marked charts; the calculation is independent of the source's chosen free tails and of the original coordinates used to construct those representatives.

## Exactly \(\kappa+1\) inverse coefficients per axis

Write \(h=\sum_{i=0}^{\delta}h_i u^i v^{\delta-i}\) and let \(a=\min\{i:h_i\ne0\}\), \(b=\delta-\max\{i:h_i\ne0\}\). Set \(u=t,v=1\) in the first chart. After dividing out \(t^a\), the relation is
\[
    t^{L-a}=H_u(t)Q_u(t)\pmod {t^{G-a}},\qquad H_u(t)=t^{-a}h(t,1),\quad H_u(0)\ne0.
\]
Consequently the order of the quotient class is exactly \(L-a\), and its normalized class is
\[
      t^{-(L-a)}Q_u(t)=H_u(t)^{-1}\pmod {t^{G-L}}.
\]
Here \(G-L=\kappa+1\); the same length is retained even if the pivot has positive order \(a\). Reversing the coordinates gives \(H_v(t)=t^{-b}h(1,t)\), the order \(L-b\) of the other quotient, and \(H_v^{-1}\bmod t^{\kappa+1}\). Taking reciprocals reconstructs the two coefficient windows \([a,a+\kappa]\) and \([\delta-b-\kappa,\delta-b]\), with entries beyond the support understood as zero. All earlier and later zeros are identified by the orders. These two windows cover the whole support: \(\delta\le2\kappa+1\), so even in the longest possible case the windows touch or overlap. Thus the **two actual marked quotient classes determine every coefficient of \(h\)** at the selected prime. Conversely any \(h\) determines these classes. No pivot determinant or independent assertion of a unit at both axes is needed.

This also gives an exact compatibility check for a pair of candidate classes of fixed degree \(\delta\): recover their orders and invert their first \(\kappa+1\) normalized coefficients, compare the overlap and the forced exterior zeros, then fill the named coefficients. No hidden coefficient can be adjusted afterward without changing at least one read. Monomial dilation in [M58801](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean#L14-L54) preserves the scalars on these named indices; it does not create a new choice of integer representatives.

## Actual source: one quotient packet already reconstructs the pivot

The source bound δ≤κ makes either of these windows long enough to cover the full pivot: after removing the marked axis factor its degree is at most δ≤κ. Thus one exact packet is equivalent to the entire nonzero field-valued auxiliary form, including scale; one independently projectivized packet still gives the entire projective form, with the one overall scalar forgotten. In particular the second chart does not impose an additional relative-scale ambiguity on actual source pivots. Its leading ratio is calculable from the projective form reconstructed from either arm. The two arms remain separate witnesses for two membership branches; redundancy for reconstruction does not make one arm’s quotient a valid filler for the other branch.

## Why a broader two-chart model can lose relative scale

Independently normalizing each series by its own first coefficient can lose the relative scale. If the reconstructed windows have a common nonzero coefficient, that coefficient determines their relative normalization. If their overlap is empty or identically zero and both exclusive portions have nonzero coefficients, one relative scalar is genuinely missing. At the division lemma’s extreme degree \(L\), take \(h=A v^L+B u^L\), \(AB\ne0\). The two inverse classes are, after stripping the known powers, constants \(1/A,1/B\). If both constants are erased independently the two records are \(1,1\), and \(A/B\) is not reconstructible. This is a finite warning about weakening the supplied records; it is not a claim that the source erases either constant.

For fixed \(\kappa,\delta\) and marked orders over a prime family, a single compatible rational pair of inverse jets gives one rational \(h\), simply by the same reciprocal-and-overlap algorithm over \(\mathbb Q\). Conversely a fixed rational \(h\) supplies the pair outside its finite denominator and leading-coefficient exclusions. Bounds for reciprocal series with common denominators, such as the [M42316 height calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/05dbe87fc2049d0f98cbcde17480b0e3922598e6/sources/project11-m42316-short-quotient-cap-companion-module.md), transfer a genuine simultaneous bound in either direction. A bound for the binomial target \((uv)^L\), or two separately projectivized bounds, is not that simultaneous hypothesis. The auxiliary form is supplied by the field-valued input at M34862:32; the calculation locates the exact common integer packet still to be controlled.

Archive parallels: [MC3 invisible ghosts and height guards](https://github.com/eliottcassidy2000/abstract-structures/blob/d254bcc516e21289a4963849f389db176f8edfc5/abstract-concepts/mc3-invisible-ghosts-are-exact-height-guards.md), [marked Hermite punctures](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md), and [Newton repair geodesics](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023). These track overlap information; they do not identify the source polynomial with a necklace ghost.
