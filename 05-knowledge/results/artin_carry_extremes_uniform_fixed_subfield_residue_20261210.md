# Extreme carry laws hold in each prescribed subfield residue

December 10, 2026. The Gaussian, exponential and factorial-scale carry thresholds control the *averaged* noninvariant bank. Here one full subfield digit block makes their conclusions uniform even on a particular (possibly very sparse) residue class. The same argument transfers the whole rare-exceedance process, not just its zero-count probability.

Let \(q=p^t\), \(s\mid t\), \(m=p^s-1>1\). In the [small carry transfer](affine_smith_small_carry_transfer_with_residue_register_20261210.md), take the raw digit columns \(S_i\) as sums of \(d\) independent uniform base-\(p\) digits per column. The subfield residue is
\[
R=\sum_{i=0}^{t-1}p^i S_i\bmod m
\]
(up to reversing the chosen indexing convention). For every residue \(a\), its exact mass is
\[
\Pr(R=a)=m^{-1}(1+(m1_{a=0}-1)q^{-d}).
\]
This follows from the single exponent uniform on \(0,\ldots,q-1\): its Fourier average at every nontrivial residue character is \(1/q\).

## Uniform removal of the residue constraint

Suppose \(A_i\) is any event depending only on a cyclic window of \(\ell\) consecutive columns at position \(i\). Let \(Z\) be the entire indicator process \((1_{A_i})_i\), and set \(v=\max_i\Pr(A_i)\). Provided \(s+\ell\le t\),
\[
 \sup_{a\bmod m}d_{\mathrm{TV}}\big(\mathcal L(Z\mid R=a),\mathcal L(Z)\big)
       =O\left(m\,p^{-sd}+(s+\ell)v\right).
\]
The bound compares distributions of the whole indexed process, so it also covers counts, disjoint-block counts, and any point-process limit derived from \(Z\).

To prove it, reserve one cyclic block of \(s\) columns. Conditional on every column outside it, the block's contribution to \(R\) is a unit \(p^b\) times the sum of \(d\) independent uniform integers on \(0,\ldots,p^s-1\): use the \(s\) digits of each exponent as its own base-\(p\) word. For every nontrivial residue character this has Fourier coefficient \(p^{-sd}\), since one such word sees each residue once plus an extra zero. Consequently for any event depending only on the complement of a complete \(s\)-block, conditioning on \(R=a\) changes its probability by a multiplicative \(1+O(m p^{-sd})\), uniformly in the event and \(a\) (in the interesting regime where the error is small).

Now set \(A_i=0\) for the at most \(s+\ell-1\) indices whose windows touch the reserved block. The resulting complete process depends only on the complementary digits, so its conditioned and unconditioned laws differ in total variation by \(O(m p^{-sd})\). Its distance to the original process is \(O((s+\ell)v)\), with or without conditioning: each deleted event individually leaves some complete \(s\)-block *outside its own* window, so the same multiplicative estimate applies before the union bound. A reserve can wrap around the digit cycle, since \(p^t\equiv1\bmod m\). This proves the result.

## Consequence for the original full-memory carry grades

Truncate the rotating geometric digit weights to a window of length \(\ell\), as in the seminar's extreme-value arguments. If the discarded deterministic error is at most \(\eta\), the full and truncated exceedance processes at threshold \(h\) differ only at sites whose truncated grade lies within \(\eta\) of \(h\). These are again \(\ell\)-window events. Therefore the same conditional and unconditional union bounds add at most \(O(t\Pr(\text{truncated grade lies within }\eta\text{ of }h))\) to the error. Whenever that term tends to zero, \(v=O(1/t)\), \(s+\ell=o(t)\), and \(m p^{-sd}\to0\), **every single nonzero residue class has the same limiting extreme-process statistics**, uniformly in the residue.

This applies in particular to any fixed proper subfield in the growing-extension regimes where the previous Gumbel/Poisson arguments already supply the truncation estimates, including the fixed-distance-from-top factorial threshold. For growing subfields it also permits \(s=o(t)\) under the same hypotheses. The point is that one sacrificial block of length \(s\), not dilution by the huge number of all field addresses, is enough to separate the local extreme from the global residue. No such claim is made for conditioning on an individual full-field residue when \(s=t\).
