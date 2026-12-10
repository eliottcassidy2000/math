# The full output word sets the mean Smith length, but leaves a quenched Gaussian law

December 10, 2026. The [proper-subfield decoupling lemma](artin_carry_extremes_uniform_fixed_subfield_residue_20261210.md) cannot apply to a completely pinned output word. Nonetheless, at fixed address dimension \(d\), its effect on the rank-one Smith length can be computed exactly, and the centered fluctuation is universal for \(d\ge3\). This is the fixed-\(d\), growing-extension regime, not the rare-event regime with \(d\to\infty\).

Fix \(p,d\) with \(d\ge2\). Put \(q=p^t,H=q-1\), condition the sum of \(d\) independent uniform exponents \(B_\ell\in\{0,\ldots,H\}\) to have a specified **nonzero full residue** \(R\bmod H\), and let \(R_i\) be its rotated residues. Put \(\rho_i=R_i/H\), let \(a_i\) be the output digits of this word, and let \(E_t\) be the rank-one Smith valuation in the [carry trace](affine_smith_small_carry_transfer_with_residue_register_20261210.md). Then the exact conditional mean is
\[
\boxed{\quad
 \frac{\mathbb E[E_t\mid R]}t
 =\frac{d-1}{2}
 +\left(1-\frac{dH}{q^d-1}\right)
     \left(\frac{\sum_i a_i}{t(p-1)}-\frac12\right).
 \quad}
\]
Thus pinning the full word can move the mean by nearly half a carry per digit; its normalized digit sum, not just its field of definition, is the missing coordinate.

For any sequence of pinned nonzero output words, when \(d\ge3\),
\[
\frac{E_t-\mathbb E[E_t\mid R]}{\sqrt t}
 \quad\Rightarrow\quad N\!\left(0,\frac d{12}\frac{p+1}{p-1}\right).
\]
The unconditioned carry law instead has \(d+1\) in the numerator. With \(d=2\), the same conclusion along a sequence with \(t^{-1}\sum_i\rho_i(1-\rho_i)\to v\) holds with variance \(v(p+1)/(p-1)\), which may vanish. There is no averaging over \(R\) in these statements.

## Exact slice means and variances

At position \(i\), the carry \(C_i\) is defined by \(\sum B_\ell=H C_i+R_i\) after rotating input exponents; their joint law is uniform subject to the rotated residue. The exact residue law for the other \(d-1\) inputs gives
\[
\mathbb E[B_1/H\mid R_i]
 =\tfrac12+\frac{R_i-H/2}{q^d-1}.
\]
Indeed the probability of a residue \(x\) for the other inputs is \(H^{-1}(1+(H1_{x=0}-1)q^{-(d-1)})\), and \(B_1=R_i\) is the unique representative of the nonzero residue \(R_i\). Thus \(\mathbb E C_i=d/2-\rho_i+d(R_i-H/2)/(q^d-1)\). Rank one reads \(f(C_i)=d-1-C_i\); summing and using \(\sum_i R_i=H\sum_i a_i/(p-1)\) proves the mean.

For \(d\ge3\), conditional one- and two-input marginals differ by \(O(q^{-1})\) in total variation from the independent uniform marginals, uniformly in \(R_i\). The same residue formula proves this for \(d-2\) remaining inputs: away from the event \(B_1+B_2\equiv R_i\) its reweighting differs from one by \(O(q^{-(d-2)})\); that event has unconditioned probability \(O(1/H)\), which cancels the factor \(H\) in the exceptional density. Thus \(\operatorname{Var}(C_i\mid R_i)=d/12+O(q^{-1})\). For \(d=2\) there are only the two slice counts \(R_i+1\) and \(q-R_i\), for carries 0 and 1 respectively; hence the variance is \(\rho_i(1-\rho_i)+O(q^{-1})\), uniformly.

## Closed-word coupling and the fluctuation law

Use the [fixed-output carry transition noted in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796872329216429). Draw \(d-1\) free input digits per step; choose the last digit to force the fixed output digit \(a\). With their sum \(S\), the next carry from \(c\) is \(\lceil(S+c-a)/p\rceil\). Because the free sum is uniform mod \(p\), the conditional mean is \((d(p-1)/2+c-a)/p\). The map is monotone in \(c\), and using the same free digits, the mean gap between two initial carries shrinks exactly by \(p^{-1}\) per step.

To compare the actual closed conditional law to an open chain, draw all free columns independently first. The closed input arrays correspond exactly to fixed points of the composition of the \(t\) resulting carry maps, by the cyclic digit bijection. With probability \(1-O(dp^{-t})\), all starting states coalesce by time \(t\) (use the expected gap from the two extreme starts), so the composition is constant and has exactly one fixed point. On the exceptional set there are at most \(d\) fixed points. Thus reweighting the free-column distribution by its number of fixed points differs from the independent one by \(O(d^2p^{-t})\) in total variation. The open chain from a fixed start and the closed solution driven by the same digits have expected differences \(O(dp^{-i})\) at time \(i\), apart from this exponentially small exceptional reweighting. Their total sums and expectations differ by \(O(1)\) in the required sense (\(O(1)\) in mean absolute difference for fixed \(d,p\), hence \(o(\sqrt t)\) in probability). Their individual carry variances also agree up to \(O(p^{-i}+p^{-t})\).

For the open chain put \(Y_i=C_i-\mathbb E C_i\), \(\varepsilon_i=Y_i-p^{-1}Y_{i-1}\). These are bounded martingale differences and
\(\sum_iY_i=(1-p^{-1})^{-1}\sum_i\varepsilon_i+O(d)\) by telescoping. The average unconditional martingale variance is
\[
t^{-1}\sum_i(\operatorname{Var}(C_i)-p^{-2}\operatorname{Var}(C_{i-1}))
 \longrightarrow(1-p^{-2})v,
\]
with \(v=d/12\) for \(d\ge3\), or the stated word-dependent limit for \(d=2\), by the slice variances. The average *predictable* variance differs from this by \(o(1)\) in probability: each summand is a uniformly bounded function of the prior carry and the fixed digit, and the covariance of two such functions decays as \(O(p^{-\text{lag}})\) by the same monotone coupling. Thus the variance of the sum is \(O(t)\). Bounded martingale differences give the Lindeberg condition, so the martingale CLT proves the claimed variance after dividing by \((1-p^{-1})^2\). Apply the closed-to-open coupling and change the sign for \(E_t=\sum_i(d-1-C_i)\). This keeps the exact word-specific centering rather than pretending that full-residue conditioning is invisible.
