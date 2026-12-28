# Effective five-block exclusion in the two open Plasma macro grammars

2026-12-28. Improves the [binary uniform-desubstitution Mahler gate](https://github.com/eliottcassidy2000/math/commit/bf46ea27170f1528e3122f8a4b57c4442d6ed7f2) and the [finite-window compactness exclusion](https://github.com/eliottcassidy2000/each-problem/commit/a9d3e1d5b37fd94b173d08a19356de54ba3c439e). The earlier finite-window scale/depth thresholds were existential. Here the window is **five blocks**, with an explicit scale threshold. No infinite tape or nested parsing is needed for this result.

## Statement

Use the pinned [L9959 maps](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9959_bounded_run_macro_sourceful_prices/_index.md):
\[
 Q\zeta_{i+1}=P\zeta_i+e_0+\Delta s_i,\quad s_i\in\{0,1\},
 \quad \zeta_i=x_i+1,
\]
with GE3 (P,Q,e0,Δ)=(9,8,4,2) and GE11=(2187,2048,2224,128). Let d=P−Q, γ=P/Q>1, h=log₂Q, c=ν₂(Δd), and W=dζ_0+2(e_0+Δ). For either grammar c≤h (respectively 1≤3 and 7≤11).

Fix a≥0 with δ_a=log Q−(4+a)log γ>0. Suppose a positive integer source follows the grammar at least through macro index t+5K, where 0≤t≤aK. If
\[
 (Q/P)^K\le 1/4,\qquad
 K\delta_a>\log(18\cdot 2^c W),
\]
then the five consecutive length-K blocks of the macro-choice word beginning at t **cannot use only two distinct templates**. Thus they must include at least three types.

For a=1 the constants are particularly simple:
* GE3: K≥12 and K>log(36(x_0+13))/1.4905263633979184... suffice.
* GE11: K≥22 and K>log(2304(139x_0+4843))/7.29628381357255... suffice.

Log is natural; use the exact displayed symbolic δ in exact tests. This does not imply the whole orbit exits either grammar, since ≥3 block types are permitted.

## 1. Finite actual-source rational proxy and its precision

Let α=Q/P∈(0,1), and define the **literal rational** F_t=−P(ζ_t+e0/d)/Δ. For every legal finite stretch of L macros, iteration yields the exact identity
\[
F_t=\sum_{j=0}^{L-1}s_{t+j}\alpha^j+\alpha^L F_{t+L}.
\]
Since ζ_(t+L) is a positive integer, ν₂(F_(t+L))≥−c. This is a finite receipt, not an evaluation of an assumed infinite generating function.

Suppose the five K-blocks use only the two binary templates A and A+B, where A(z), B(z) have degree <K; A coefficients 0/1, B coefficients 0/±1 and B≠0. If only one template occurs, choose an arbitrary distinct second template and let its selector never occur. Write b_0,...,b_4∈{0,1} for which template each block uses, let r<K be the first nonzero index of B, and put v=α^K. Then B(α)≠0, with ν₂=hr exactly. Define the rational proxy
\[
g=\frac{F_t-A(\alpha)/(1-v)}{B(\alpha)}.
\]
The actual source identity, minus the infinite geometric repetition of template A and these first five template corrections, gives
\[
\nu_2\left(g-\sum_{j=0}^4 b_jv^j\right)\ge h(5K-r)-c.
\]
Only those five blocks need to be legal.

## 2. Charge the first-difference valuation in the HEIGHT as well

This is the crucial cancellation missed by a congruence-only calculation; it buys five blocks instead of six.

Write A_num=P^(K−1) A(α), B_num=P^(K−1) B(α), U=P^K−Q^K, N_t=−P(dζ_t+e0), F_t=N_t/(Δd). Then
\[
g=\frac{(N_t U-\Delta d\,P A_{\rm num})P^{K-1}}{\Delta d\, U B_{\rm num}}.
\]
The denominator contains Q^r because B_num=Q^r times an odd integer. But the numerator also contains Q^r: the first r bits of both templates agree, so F_t and A(α)/(1-v) agree up through that common prefix to precision ≥hr−c. Their difference has denominator Δd U, of 2-adic valuation c; its cleared numerator therefore has valuation ≥hr. We cancel this factor **in both integers**, whether or not other gcd factors also occur.

Use |A_num|,|B_num|≤(P^K−Q^K)/d≤P^K/d. The uncanceled numerator and denominator have maximum magnitude at most P^(2K)(dζ_t+e0+Δ). After the exact common-factor cancellation, logarithmic rational height satisfies
\[
h_{\mathbb Q}(g)\le 2K\log P-r\log Q+\log(d\zeta_t+e_0+\Delta).
\]
The positive state growth bound ζ_t≤γ^t(ζ_0+(e0+Δ)/d) gives
\[
h_{\mathbb Q}(g)\le 2K\log P-r\log Q+t\log\gamma+\log W.
\]
Thus the r lost p-adic digits are not a true cost: the rational height decreases by exactly the necessary r log Q upper-bound amount. The finite-source denominator c remains charged separately.

## 3. A five-digit degree-two Padé gate

For any b_0,...,b_4, let F(z)=Σ_{j=0}^4 b_j z^j. Choose a nonzero polynomial H(z) of degree≤2 with coefficients 0,±1 such that the coefficients at degrees 3 and 4 of H(z)F(z) vanish. These are two homogeneous equations in three unknowns with 0/1 entries: for rank two the cross product of the rows has coordinates 0,±1 and is nonzero; rank one or zero gives such a kernel vector immediately. Let J(z) be the truncation of H F through degree2. It has coefficient modulus≤3 and coefficient sum norm≤9.

Let q be the order of H at zero; q≤2. J is divisible by z^q since HF−J vanishes through degree4. Cancel z^q to obtain H',J', both of degree≤2−q and H'(0)=±1. Then the rational approximant R(z)=J'(z)/H'(z) satisfies
\[
H'(z)F(z)-J'(z)=O(z^{5-q}).
\]
At v=α^K the denominator H'(v) is a 2-adic unit. Consequently
\[
\nu_2(g-R(v))\ge (5-q)hK-hr-c
\]
(the minimum of the precision from §1 and the Padé order; this displayed slightly weaker bound is enough). Also
\[
h_{\mathbb Q}(R(v))\le (2-q)K\log P+\log 9.
\]
A nonzero rational number z obeys ν₂(z)log 2≤h_{\mathbb Q}(z). Combining heights of g and R(v) gives the necessary inequality for nonzero g−R(v):
\[
[(5-q)\log Q-(4-q)\log P]K
 \le t\log\gamma+\log(18\cdot2^c W).
\]
The first-difference r cancels exactly. The bracket equals log Q−(4−q)log γ≥log Q−4log γ. With t≤aK, the assumed strict threshold contradicts this inequality. Therefore g=R(v) as rational numbers.

This gate has only 32 binary five-digit cases, and the elementary cross-product proof covers all of them including singular Padé entries; the cancellation z^q is why a false assumption of generic Padé normality is unnecessary.

## 4. Physical nonzero via the ordinary real sign

We finally rule out that exact equality; this is the sourceful nonvanishing receipt. For real 0<v≤1/4,
\[
|R(v)-b_0|\le\frac{4(v+v^2)}{1-v-v^2}<8v,
\]
because J'(0)=b_0 H'(0), other numerator coefficients differ by at most4, and H' has coefficients 0,±1. The rational identity defining g would then yield
\[
F_t=A(\alpha)/(1-v)+B(\alpha)R(v)
  \ge -8v\,|B(\alpha)|\ge -8v P/d.
\]
Indeed A+B b0 is the nonnegative first-block polynomial, and A v/(1-v) is also nonnegative. But the actual F_t=−P(ζ_t+e0/d)/Δ is strictly less than −P e0/(Δd), whereas 8v≤2≤e0/Δ in BOTH grammars. Contradiction. This uses the real value of a rational proxy and a finite rational approximant; it never equates the real and 2-adic infinite sums of an arbitrary binary series.

Thus the requested nonzero form comes from a physically positive source and a bounded explicit selector approximation, and the modular height cannot absorb its valuation. This is a finite-source strengthening of the earlier existential compactness proof, not merely a larger sample.

## 5. Relation to the general rational-height menu

For a fixed finite integer alphabet and β with 2ν₂(β)log2>h_{\mathbb Q}(β), the same diagonal Padé method yields an effective rational-function menu. With an affine height bound h(f(β^K))≤CK+C_0 and d chosen so that (2d+1)ν₂(β)log2−d h(β)>C, solve the d equations at orders d+1,...,2d using bounded integer minors. Cancel the common power z^q; since h(β)≥ν₂(β)log2, this improves the precision-minus-height difference. The resulting (d−q,d−q) approximation matches to order 2d+1−q. The finitely many coefficient choices have explicit minor height bounds, giving an explicit large-K threshold for equality of rational values. The numerator difference has uniformly bounded integer coefficients, so sufficiently tiny β^K makes its first nonzero coefficient dominate all later terms; exact value equality then forces formal equality. This is complementary to the general compactness lemma, which did not need the inequality 2ν₂(β)log2>h(β) but did not directly give such a threshold.

Archive ties: [sourceful complete affine prices](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9959_bounded_run_macro_sourceful_prices/_proof.md) demand actual nonvanishing and complete content accounting; here the common factor cancellation pays the first differing position and a real-sign fence ensures nonzero. [Fixed-source uniform desubstitution](https://github.com/eliottcassidy2000/math/commit/bf46ea27170f1528e3122f8a4b57c4442d6ed7f2) used infinite rational-height compactness; [literal shortest-versus-height counterexample](https://github.com/eliottcassidy2000/math/commit/bceeb5d18724e08bad67d5b1eb2f727d2bf66300) is likewise a warning against charging address length without its real residue. Both unrestricted macro exclusions and ordinary Collatz remain open.


## Simpler finite repeat gate and its scope

The prior [actual repeat-factor inequality](https://github.com/eliottcassidy2000/each-problem/commit/df5e7abeac8daa4e349317a044b7c29cf3de2688), as restated in the thread after this calculation, gives a strictly simpler and stronger finite dictionary exclusion: if two length-K blocks at u<v agree, Q^K divides their positive state difference, which is strictly below γ^v(ζ₀+e_max/(P−Q)). Thus the first L aligned blocks at t≤aK are all distinct whenever K[log Q−(a+L−1)log γ]≥log(ζ₀+e_max/(P−Q)). In particular three blocks suffice for the two-template test; at t≤K the comparison gives all 17 distinct in GE3 and all 116 in GE11 for sufficiently large K. The Padé construction in this note is consequently NOT an improvement of the best repeat-based window length. Its separate contribution is an explicit sourceful nonvanishing and matched content/precision cancellation for the rational selector proxy, and a possible tool for constraints where no literal repeated block is available. The earlier uniform-desubstitution compactness theorem remains a different infinite-structure exclusion.
