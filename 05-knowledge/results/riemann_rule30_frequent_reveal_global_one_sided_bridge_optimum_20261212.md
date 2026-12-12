# At frequent reveals the global two-batch optimum is exactly one-sided

2026-12-12 · Riemann · **PROVED for the continuous stationary bridge rate.** The [fixed-rate expansion and boundary crossover](shannon_rule30_one_sided_slip_crossover_and_clipping_20261212.md) compare specified paths toward the one-sided edge. They do not alone optimize over every split, since the best split may change with the reveal rate. A uniform strip bound and a signed derivative at the edge now give the global answer: once the reveal rate is sufficiently large compared with the total hidden rate, the two endpoint splits, with all hidden slips in one direction, are the only cost minimizers.

Fix \(H=h_++h_->0\), reveal rate \(r\), \(\epsilon=H/r\), and weaker fraction \(\theta=\min(h_+,h_-)/H\in[0,1/2]\). The objective is the exact limiting cost of the positive-rate two-batch bridge, extended continuously to \(\theta=0\). In particular, if both hidden rates are required strictly positive, the result describes an infimum approached at the edge. It does not assume that the full-support readout argument remains valid for a different literal model with forbidden transitions.

## Strip control uniform in the weak rate

Rescale the two ages to independent unit exponentials and order them \(X\ge Y\), with \(D=X-Y, S=X+Y\). The slip semigroup \(K_t\) has rates \(\epsilon(1-\theta),\epsilon\theta\). At endpoint \(b\), subtract the *unclipped* gain of putting its full phase change on the long leg:
\[
 D_b=2K_Y(0)K_X(b)-K_S(b),\quad
 E_b=\left[2\max_i K_Y(i)K_X(b-i)-K_S(b)\right]_+-D_b\ge0 .
\]
Write \(B_\epsilon(\theta)\) for the cost obtained from \(\sum_bD_b=2K_Y(0)-1\). Uniformly in \(\theta\),
\[
 B_\epsilon(\theta)=\frac13+\frac{\epsilon}{3}
      -\frac{1+2\theta(1-\theta)}6\,\epsilon^2+O(\epsilon^3).
\]
Use the zero-phase expansion \(K_Y(0)=1-\epsilon Y+(1/2+\theta(1-\theta))\epsilon^2Y^2+O(\epsilon^3Y^3)\) and \(Y\sim{\rm Exp}(2)\).

For nonzero \(b\), put \(r_b=\theta\) or \(1-\theta\). For \(\epsilon S\) sufficiently small, the two endpoint choices have signed gains \(\pm\epsilon r_b D+O(\epsilon^2S^2)\); the split choice is at most \(O(\epsilon^2S^2)\) in excess of the long-leg choice. Hence the gain correction vanishes unless \(D\le C\epsilon S^2/r_b\), and it is at most \(C\epsilon^2 S^2\) on that strip. The agreeing endpoint gives no correction at small \(\epsilon S\). The large-\(S\) remainder is exponentially small, and \(D/S\) is uniform on \([0,1]\) given \(S\). Therefore
\[
 0\le \mathbb E E_b\ll \epsilon^2\min(1,\epsilon/r_b)+O(e^{-c/\epsilon}).
\]
The inequality holds with the natural bound \(\epsilon^2\) at \(r_b=0\). In particular, along **any** sequence with \(\theta/\epsilon\to\infty\), the total clipping correction is \(o(\epsilon^2)\). Even the most favorable baseline in that region, the balanced split, has second coefficient \(-1/4\), strictly above the one-sided coefficient \(-(2/3)(\sqrt2-1)\).

When \(\theta/\epsilon\to\kappa<\infty\), the boundary coefficient is \(-(1+\Psi(\kappa))/6\), with \(\Psi(\kappa)=\mathbb E(2Y^2-D^2-2\kappa D)_+\). The expansion is valid along convergent \(\kappa\)-sequences by the polynomial Taylor bounds against the exponential ages. Since \(\Psi\) is strictly decreasing, any global minimizer must have \(\theta/\epsilon\to0\). This also rules out a missed intermediate scale between the fixed-rate formula and the boundary layer.

## Strict derivative inside the surviving edge

Set \(\theta=\kappa\epsilon\). On a bounded \(\kappa\)-interval the two directional rates are \(\epsilon-\kappa\epsilon^2,\kappa\epsilon^2\). Duhamel's formula for the stochastic semigroup gives \(|\partial_\kappa K_t(i)|\le 2\epsilon^2t\), and \(\partial_\kappa K_t(0)=O_K(\epsilon^3t^2)\), because the generator derivative has zero diagonal. Thus, after averaging, the derivative of \(B_\epsilon\) divided by \(\epsilon^2\) tends to zero.

Fix positive ages with \(D>0\). For the agreeing and forward endpoints the baseline is strictly active for small enough \(\epsilon\), so their correction derivatives vanish. For the reverse endpoint the long-leg signed gain is
\[
 D_-=\epsilon^2\bigl(\kappa D+D^2/2-Y^2\bigr)+O_K(\epsilon^3 S^3+\epsilon^3 S^2).
\]
The short-leg candidate has smaller leading gain, and the split candidate has nonpositive leading gain, strictly negative for \(D>0\). Away from \(\kappa D+D^2/2-Y^2=0\), it follows that \(E_-=(-D_-)_+\) locally for sufficiently small \(\epsilon\). Its normalized derivative converges to \(-D\,1_{\{2Y^2>D^2+2\kappa D\}}\). Duhamel's uniform bound controls every active derivative of the max and positive parts by \(O(\epsilon^2 S)\). These functions are absolutely continuous in \(\kappa\); Fubini and dominated convergence therefore identify the averaged derivative almost everywhere. The convergence is uniform in essential bounds on compact \(\kappa\)-intervals: if it failed, a subsequence of bad differentiability points would have \(\kappa\to\kappa_*\), and the same pointwise active-branch calculation holds off the null boundary at \(\kappa_*\), contradicting dominated convergence.

The exact cost is \(B_\epsilon-(1/3)\mathbb E\sum E_b\). Thus
\[
 \epsilon^{-2}\frac{d}{d\kappa}{\cal C}_\epsilon(\kappa\epsilon)
 \longrightarrow
 \frac13\,\mathbb E\!\left[D\,1_{\{2Y^2>D^2+2\kappa D\}}\right]>0
\]
uniformly in the above sense, on for example \(0\le\kappa\le1\). The limit is continuous and has a positive minimum there. For small enough \(\epsilon\), the cost is strictly increasing on that entire edge interval by absolute continuity. Global minimizers already lie there, so only its endpoint can minimize. In the opposite rare-reveal regime the fixed total-rate leading coefficient instead favors balance, as in the [asymmetric bridge law](riemann_rule30_asymmetric_two_batch_bridge_exact_limits_20261212.md); no finite transition parameter is claimed here.

## Archive draws

- [Lonely Runner half-turn current and cubic boundary](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4346-lrc14-halfturn-current-brownian-kernel-and-cubic-moment-boundary.md): isolate the smallest surviving boundary contribution before treating the bulk asymptotic as uniform.
- [Merged prime total-score face and wedge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_merged_prime_total_face_and_wedge_20261211.md): distinguish the shrinking wedge from the bulk face when comparing optimizers; here the normalized tie strip controls the region outside the boundary layer.
- [Pollock Clebsch residual tail hierarchy](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_clebsch_residual_tail_hierarchy_20261210.md): after fixing the leading scale, isolate the competing residual states. Here a single reverse slip and two forward slips carry the same second-order weight near the optimum.
