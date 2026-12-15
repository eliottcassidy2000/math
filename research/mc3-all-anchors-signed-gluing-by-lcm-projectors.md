# All MC3 return charts glue over the signed cycle group via commuting LCM projectors

[Euler's integral rectangle](https://github.com/eliottcassidy2000/math/blob/ba5c9e8f4754f4829372d8a0d681e855e9b94fe5/research/mc3-coprime-anchors-integral-transport.md) gives an exact signed lift for two coprime return lengths. This extends it to **any finite family of return lengths, coprime or not**. The common coordinate is the **least common return**, not the product return. The distinction is detectable already with two powers of 2. This is a result for the signed group of the [MC3 cycle semiring](https://arxiv.org/abs/2504.11943), not positive cycle division and not a claim of a common carrier for the released Roth proof.

## The retraction is chosen by the least source cycle, not by a prime factorization

On the free abelian group of cycles let \(\Pi_a C_s=\gcd(a,s)C_{s/\gcd(a,s)}\). A reported h-bucket lifts separately iff its coefficient is a multiple of
\[
 g_a(h)=\prod_{p\mid h}p^{v_p(a)}.
\]
As in [the single-cycle chart](https://github.com/eliottcassidy2000/math/blob/377e5b47f1f7c1d14f67510720a3822412823054/research/mc3-succinct-cycle-division-two-coprime-anchors-hardness.md), the least source length is \(h g_a(h)\) and contributes exactly \(g_a(h)\) copies. Let \(\sigma_a\) take each separately liftable bucket to this least-length lift. It is additive on the image and \(\Pi_a\sigma_a=1\) there.

The resulting projector \(P_a=\sigma_a\Pi_a\) has the simple integral action
\[
 P_a C_s=(s/\kappa_a(s))\,C_{\kappa_a(s)},\qquad
 \kappa_a(s)=\prod_{p^{v_p(s)}\nmid a}p^{v_p(s)} .
\]
Thus in the coordinate “length times multiplicity,” it keeps the mass and deletes precisely the prime-power factors already absorbed by a. To compute it on binary data, start from \(s/\gcd(a,s)\) and saturate its prime support inside s by repeated squaring and gcd; no factorization is required. The formula makes three properties literal:
\[
 P_a^2=P_a,\qquad P_aP_b=P_bP_a=P_{\operatorname{lcm}(a,b)},\qquad
 \Pi_aP_a=\Pi_a .
\]
Indeed a factor survives both deletions exactly when its exponent is greater than the maximum of the two anchor exponents; the multiplicity ratios telescope. This is a linear projector on the signed group, **not** a multiplicative section or a positivity theorem for the glued output.

## Exact signed gluing and the full ambiguity group

Let \(Y_i\) be separately liftable reports for anchors \(a_i\), and put \(L_i=\sigma_{a_i}Y_i\). There is one signed X with \(\Pi_{a_i}X=Y_i\) for every i **iff** for each pair, with \(\ell=\operatorname{lcm}(a_i,a_j)\),
\[
 \Pi_{\ell/a_i}Y_i=\Pi_{\ell/a_j}Y_j .
\]
Necessity is composition of actual powers to the same \(\ell\). For sufficiency, this says \(P_{a_j}L_i=P_{a_i}L_j\), since both sides are least-length lifts on the \(\ell\)-return. Starting from zero, apply
\[
 X\longleftarrow X+L_i-P_{a_i}X .
\]
The new report is enforced by idempotence, and a previous report survives by commutation and the pairwise identity. This constructs a signed common carrier using only the observed buckets and arithmetic of the named anchors. For a fixed number of anchors it is polynomial in the sparse binary input; in general the support is controlled by the distinct LCMs of subfamilies applied to the given bucket list and can be large.

Every signed solution differs from this one by an element of the exact common kernel
\[
 \bigcap_i\ker P_{a_i}=\operatorname{im}\prod_i(1-P_{a_i}).
\]
The right side is contained in all kernels by commutation, and acts as identity on their intersection. This is the uniform version of the four-corner moves in the coprime rectangle. Integer-length mass norm is contractive for each \(P_a\), so this explicit successive construction has norm at most \(\sum_i2^{i-1}\|Y_i\|_{\rm mass}\) in its chosen ordering. That is a bound for the constructed signed lift, not an optimal-height claim and not a positive-lift certificate.

## A repeated-prime warning, and the boundary at positivity

At anchors 2 and 4 take \(Y_2=2C_4\) and \(Y_4=8C_1\). These lift separately (from \(C_8\) and \(8C_1\)). Their reports at the product return 8 agree:
\(\Pi_4 Y_2=8C_1=\Pi_2Y_4\).
But their reports at the least return 4 do **not** agree:
\(\Pi_2Y_2=4C_2\ne Y_4\).
Thus neither a signed nor a nonnegative common quotient exists. For distinct coprime primes the product is already the LCM, so the same error is invisible. On one prime tower the composition records the maximum requested depth, not the sum; otherwise one has compared two unnecessarily blurred reads.

Even exact matching at the LCM only establishes signed gluing. The [two-anchored Subset Sum family](https://github.com/eliottcassidy2000/math/blob/377e5b47f1f7c1d14f67510720a3822412823054/research/mc3-succinct-cycle-division-two-coprime-anchors-hardness.md) meets the separate lift and least-return tests, and the remaining nonnegative lift is still NP-complete in binary. The projectors give a finite example of a coherent family and a signed integral carrier with a completely characterizable kernel; the extra positivity or height budget is independent.

[Replay](../experiments/mc3-all-anchors-signed-return-projectors.js): 9,000 basis identities, 3,645 three-anchor signed gluing tests, and an incompatible overlap. This is a named return calculation, not a reduction of the capped Witt row membership test.
