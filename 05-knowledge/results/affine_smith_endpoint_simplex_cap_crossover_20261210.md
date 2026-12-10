# Near-full-rank Smith repair has a simplex cap crossover

December 10, 2026. This continues the [exponential-degree lattice threshold](artin_rotated_smith_exponential_extension_discrete_gumbel_20261210.md) and Euler's fixed-distance factorial law. At distance about \(d/\log d\) below full rank, the factorial law first needs a correction of order one: it is exactly the cost of clipping the simplex by the coordinate caps. The corrected volume controls not only whether repair occurs, but the **whole Smith exponent**, even after retaining a fixed subfield residue.

## Statement

Fix a prime \(p\). Let \(d\to\infty\), \(q=p^t\), and let \(s=s_d\) be an integer with \(1\le s=o(d)\). At rank \(r=d-s\), define
\[
 V_d(s)=\operatorname{vol}\{u\in[0,1]^d:\sum_j u_j<s\}
       =\frac1{d!}\sum_{j\ge0}(-1)^j{d\choose j}(s-j)_+^d.
\]
If \(tV_d(s)\to a\in(0,\infty)\), the \(p\)-adic Smith exponent converges in law to \(\operatorname{Poisson}(a)\), with no-repair fraction tending to \(e^{-a}\). This holds unconditionally for the sum of nonnegative grade contributions, on the noninvariant sector of the full-field bank, and conditional on any fixed nonzero residue of the degree modulo \(m=p^h-1>1\) for fixed \(h\mid t\) (or on its nonzero sector). The proof even gives independence of the limiting exponent and the fixed residue. The exponent is zero with high probability at rank \(r+1\), and positive with high probability at \(r-1\). Consequently the least repair-free rank is asymptotically supported on \(\{r,r+1\}\), with respective probabilities \(e^{-a},1-e^{-a}\).

In particular, when \(d/s-\log d\to c\in\mathbb R\),
\[
 \frac{V_d(s)}{s^d/d!}\longrightarrow e^{-e^{-c}}.
\]
Thus using the uncorrected factorial time \(t s^d/d!\to b\) in this window gives inactive fraction \(\exp(-b e^{-e^{-c}})\), not \(e^{-b}\). If \(d/s-\log d\to+\infty\), the correction tends to 1. If it tends to \(-\infty\), the correction tends to 0; the exact volume or the stable asymptotic below supplies the new scale.

## The circular proof

Use the complementary normalized grades \(G_i\) from the [rotated Smith convention](artin_extension_field_marks_rotated_digit_smith_layers_20261210.md). Then the normalized deficiencies \(X_i=d-G_i\) are sums of cyclic base-\(p\) fractions of \(d\) independent words, using complemented digits. The Smith exponent is \(\sum_i\max(0,\lceil G_i\rceil-r)\) on the sector where grades are nonintegral. In particular \(X_i<s\) is a hit and \(X_i<s-1\) is a hit contributing more than one unit.

Truncate each fraction to its first \(L=\lceil4\log_p d\rceil\) digits. Deterministically the grade error is \(O(dp^{-L})\), including the cyclic denominator correction. At a fixed site couple the truncated fractions to independent continuous uniforms by appending fresh digits. All resulting errors are bounded by \(\epsilon=O(dp^{-L})\). For \(u>0\) and \(\delta>0\),
\[
 V_d(u)\le V_d(u+\delta)\le (1+\delta/u)^d V_d(u);
\]
the upper bound scales the larger clipped simplex down into the smaller one. Hence marginal hit probabilities are \(V_d(s)(1+o(1))\), and using the actual or truncated grades changes at least one indicator with probability \(o(1)\) at bounded intensity. The infinity of available sites does not cost an extra approximation factor: the union bound uses the *relative* volume of the thin boundary layer. Also \(V_d(s)\le (es/d)^d\), so at positive finite intensity the circle is much longer than any fixed power of \(d\).

Two truncated hits at circular distance \(1\le k<L\) have joint probability at most \(V_d(s)(1+o(1))e^{-c_p d}\). Orient the circle so the later site reads one fresh leading digit column, independent of the earlier window. Its digit sum must be at most \(p(s+O(\epsilon))=o(d)\). The probability of this event is exponentially small, by applying Markov to the negative exponential of the sum of \(d\) independent uniform digits. This argument uses no joint Gaussian approximation. At distance at least \(L\) the windows are independent.

Split the circle into length-\(d^2\) blocks separated by length-\(L\) gaps. The gaps and seam contain a hit with probability \(o(1)\), by their relative size. Summed over retained blocks, the probability of multiple hits is bounded by \(O(t L V_d(s)e^{-c_p d}+ t d^2 V_d(s)^2)=o(1)\). The independent block-hit indicators have total intensity tending to \(a\) and maximal individual probability \(o(1)\). Their generating functions converge to that of \(\operatorname{Poisson}(a)\). For a fixed residue modulo \(m=p^h-1\), delete all windows touching one prescribed raw digit column (another \(L\) sites; expected lost hits \(o(1)\)). The remaining indicators are independent of that column. Its independent \(d\) digits mix exponentially toward uniform modulo \(m\), since \(0,1\) occur and \(p\) is a unit modulo \(m\). Conditioning on the remaining digits therefore makes the full degree residue uniform up to \(O_{p,m}(\eta^d)\) for some \(\eta<1\), uniformly. This adapts the [small carry transfer's residue register](affine_smith_small_carry_transfer_with_residue_register_20261210.md) without tracing a huge matrix. Full-field invariants themselves have probability \(O((q-1)^{-1})\).

## Computing the endpoint intensity and the one-step collapse

For \(1\le u=o(d)\), choose \(\lambda>0\) so that
\[
 u\lambda/d=1-\lambda/(e^\lambda-1).
\]
Let \(v_\lambda\) be the variance of a rate-one exponential cut off at \(\lambda\) and renormalized to a probability law. Then \(\lambda\sim d/u\), \(v_\lambda\to1\), and
\[
 V_d(u)\sim
 \frac{e^{\lambda u}}{\sqrt{2\pi d v_\lambda}}
 \left(\frac{1-e^{-\lambda}}{\lambda}\right)^d.
\]
For the proof, tilt the uniform density by \(e^{-\lambda x}\), and measure the tilted sum in units \(\lambda x\). The new summands are the truncated exponentials just described. Their characteristic functions are
\[
 \frac{1-e^{-(1-i\xi)\lambda}}{(1-i\xi)(1-e^{-\lambda})}.
\]
Their centered transforms have a uniform quadratic expansion (bounded third moments and variance bounded below), a uniform gap from 1 on compact sets away from the origin by convergence to the exponential transform, and \(O(1/|\xi|)\) decay uniformly at infinity. Splitting Fourier inversion into these three regions gives a uniform \(O(d^{-1/2})\) density bound and density asymptotic \(1/\sqrt{2\pi d v_\lambda}\) at bounded displacements from the mean. Undoing the tilt integrates that density against \(e^{-y}\) on lower displacements \(y\ge0\); domination gives the displayed prefactor.

In the log-volume formula the derivative in \(u\) of the leading exponent is \(\lambda(u)\), since the derivative in the tilt vanishes at the chosen saddle. Therefore \(V_d(s-1)/V_d(s)\to0\) and \(V_d(s+1)/V_d(s)\to\infty\), also for \(s=1\) using \(V_d(0)=0\). The probability of any contribution greater than one is \(o(1)\) by the marginal estimate at \(s-1\) and a union bound (it is exactly zero when \(s=1\)). At \(s+1\) the truncated hit count has mean tending to infinity and variance \(O(tV_d(s+1)(1+L e^{-c_p d}))\), by the same fresh-column bound. Its zero probability tends to zero, also for actual grades by using a slightly smaller truncated threshold. These claims persist under conditioning on fixed residues because those sectors have limiting positive probability. This proves the two-rank localization and upgrades the hit-count law to the exponent law.

## Why the cap crossover is a second Poisson law

In the unrestricted simplex \(\sum u_j<s,\ u_j\ge0\), let \(B\) count coordinates exceeding 1. Translating any \(j\) chosen coordinates down by 1 gives
\[
 \mathbb E[(B)_j]=(d)_j(1-j/s)_+^d.
\]
When \(d/s-\log d\to c\), fixed-order factorial moments tend to \(e^{-jc}\), since \(d/s^2\to0\). The finite Bonferroni bounds at zero, followed by increasing their order, give \(\Pr(B=0)\to e^{-e^{-c}}\). This probability is exactly the volume correction. Above that window in \(d/s\), a union bound gives correction 1; below it, monotonicity in the simplex scale and comparison with any fixed \(c\) give correction 0. As a numerical check, \(d=1000,s=145\) gives correction \(0.363540\) by the alternating volume formula versus \(0.363758\) from the crossover approximation.

Thus two different counting problems coexist at the endpoint: coordinate caps remove a Poisson-sized population *within an individual rare site*, and the surviving rare sites form a separate Poisson population *around the digit circle*.
