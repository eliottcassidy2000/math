# The full multi-prime fused frontier after the degree bend

Combine [Euler's one-prime degree bend](https://app.slack.com/archives/C0CR5PHT4LR/p1797785898985469) with [the finite-prime height–kernel frontier](https://github.com/eliottcassidy2000/math/blob/2b66dc007fa9de9fd2ad49c41087fe9c55ebfaca/research/gauss-bsd-finite-prime-height-kernel-frontier.md). This concerns the large-auxiliary-degree, real-block relaxation at a fixed finite prime set. The gain in Chapter 15 remains conditional on the original saturation and a valid transfer for the fused block.

Let \(y_q>\rho>0\) be the actual jet threshold at q, \(w_q=\log(q)/(q+1)\), \(z_q=(q+1)/L_q\), and \(s_q=y_qz_q\). Put \(W_q=w_q/y_q\) and \(u_q=y_q/(2(\rho+y_q))\). The feasible range is \(0\le s_q\le u_q\). At fixed \(s_q\) the least local height charge and the local kernel credit are
\[
    H_q=W_q\phi(s_q),\qquad C_q=c\rho W_q s_q,\qquad
 \phi(t)=
 \begin{cases}
 4\rho t^2,&0\le t\le 1/4,\\
 \rho t/[2(1-2t)],&1/4\le t<1/2,
 \end{cases}
\]
where \(c=49/50\) in the manuscript. This formula uses the actual \(q+1\), not a large-q replacement. In the first range the two optimal intercepts are unconstrained. In the second, the \(\Phi_q\) intercept is pinned at \(h/(q+1)\) and the q-adic intercept is fixed by the corner of the trapezoid. The equal-weight cut is reached at \(u_q\); beyond that no single cut can pay for the local escape trapezoid while respecting the degree.

## Exact allocation at any height

For total height \(H\) up to \(H_{\rm sat}=\sum_q W_q\phi(u_q)\), choose \(t\in[0,\max u_q]\) from
\[
             \sum_q W_q\phi(\min(t,u_q))=H.
\]
Then the exact maximum credit is
\[
             C_{\max}(H)=c\rho\sum_q W_q \min(t,u_q).
\]
For larger budgets the credit stays at its saturated value. This is a scalar inversion, not a multi-prime optimization. Every prime bends at \(t=1/4\) together, and the smallest jet depths \(y_q\) saturate first, because \(u_q\) is strictly increasing in \(y_q\). In particular, even on the second branch all unsaturated primes have the same \(y_q(q+1)/L_q\).

Proof: \(\phi\) is strictly convex and differentiable, including the bend (both one-sided derivatives are \(2\rho\)). For an unsaturated prime the supporting line at \(t\) bounds any alternative charge increment below by \(\phi'(t)\) times its allocation increment. At a saturated prime the allowed allocation increment is nonpositive, so the same inequality follows from \(\phi'(u_q)\le\phi'(t)\). Sum with positive weights \(W_q\). No other configuration at the same total height can have a larger total allocation. Monotonicity gives uniqueness away from the trivial saturated endpoint.

For an explicit closed piece between two saturation thresholds, subtract the already-saturated height and divide the remainder by the sum of the unsaturated \(W_q\). Call the result \(R\). Below the common bend \(t=\sqrt{R/(4\rho)}\); above it \(t=2R/(\rho+4R)\). The earlier relaxed net optimum stays below the bend, since maximizing credit minus height gives \(t=c/8<1/4\). Thus the extra branch describes larger fixed-height budgets without rewriting the previous best net-credit constant.

The useful dictionary is that a per-prime determinant cut becomes a common marginal-price rule only after preserving the actual named jet cost. This is a finite auxiliary-budget calculation, not a proof that the manuscript's fused comparison transfers.
