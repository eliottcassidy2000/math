# Brownian forecasting on the boundary-energy clock

This strengthens [Weil's growing-prefix split](https://app.slack.com/archives/C0CR5PHT4LR/p1796941394990879) from two Gaussian snapshots to the full prediction path, building on the [reverse-martingale run decomposition](https://github.com/eliottcassidy2000/math/blob/a3002f4b5abcd127d6f0e3b5d30270c4b0574882/05-knowledge/results/fixed_ray_angular_run_gaussian_20261210.md).

For arbitrary digit sets and a fixed nonzero core polynomial, let L_J be the centered angular log of the radial product at r_J=exp(−2^(-J)). Assume that the number of runs below J tends to infinity. Let P_{J,m}=E[L_J | first m binary angle bits]. Define the energy clock
\[
t_J(m)=\frac{\sum_{k<m,\ k\le J} w_k^2}{\sum_{k\le J} w_k^2},\qquad
w_k=\sum_{j\le k}2^{j-k}e_j,
\]
where e_j are the signed start/end markers of the truncated runs. Then the normalized path of prefix forecasts, indexed by t_J, converges in D[0,1] to standard Brownian motion. The limit holds for every spacing pattern of the runs. The step function is taken right-continuously and uses the largest prefix with t_J(m)≤t; zero-energy ties are immaterial.

This yields a pathwise prediction statement: for fixed b>0 and t>0, the chance some revealed prefix up to energy t pushes the normalized forecast above b tends to 2(1−Φ(b/√t)). The asymptotic maximum forecast over all prefixes through J+1 is half-normal. This is an angular average, not a statement at exceptional dyadic angles, and does not assume any result on the future Fermat digit set.

## One uniform replacement for all prefixes

Write h=g−(g∘T)/2 with g=log|1−exp(2πiθ)|, Tθ=2θ mod 1. The cited decomposition supplies
\[
L_J=M_J+R_J,\quad M_J=\sum_{k=0}^J w_k h\circ T^k,\quad
\|R_J\|_2=O(1),\quad
V_J=\operatorname{Var}(M_J)=\|h\|_2^2\sum_{k\le J}w_k^2\to\infty .
\]
We normalize by √V_J; the angular log's own standard deviation is asymptotic to it. Doob's L² inequality makes the supremum over prefix filtrations of the projected R_J error O(1) in L². Terms with k≥m have no conditional mean given the first m bits, since they are centered and use only later bits. Thus it remains to compare the projection of the terms k<m to the raw partial sum, simultaneously for all m.

If D_ell is the dyadic projection of h on its first ell bits, then
\[
\|h-D_\ell h\|_4\ \ll\ (1+\ell)2^{-\ell/8}.
\]
For example, approximate on dyadic cells by zero on the strips of width 2^(-ell/2) around the logarithmic singularities and use sampled values elsewhere. The strips cost the displayed bound by integration of the fourth power of a logarithm, and off the strips the derivative bound O(2^(ell/2)) gives a smaller error. Conditional expectation is an L⁴ contraction, so the projection error costs at most twice the approximation error.

For each m, Minkowski bounds the L⁴ norm of its partial-sum projection error by the convolution of |w_k| with this summable sequence at m. Young's discrete convolution inequality gives
\[
\sum_m\| E[M_J\mid\mathrm{bits}_m]-\sum_{k<m}w_k h\circ T^k\|_4^4
\ \ll\ \sum_{k\le J}|w_k|^4\ \ll\ V_J.
\]
Consequently the supremum error is O(V_J^(1/4)) in L⁴, regardless of the spacing or the total number of digits J. After normalization it is o(1) in probability. This is the additional ingredient needed to go from fixed observation times to a statement about first passages.

## Reverse the martingale, but not the information clock

The partial sums in increasing k are the time reversal of the reverse martingale used for the terminal Gaussian theorem. In reversed index order truncate its path at a deterministic share of total energy. The sum of normalized fourth moments is O(1/V_J), so the maximum jump vanishes in L² and the conditional Lindeberg condition holds. The predictable quadratic variation is
\[
V_J^{-1}\sum_{k\text{ included}}w_k^2\, (Lh^2)\circ T^{k+1}.
\]
Its expectation is the corresponding share of the energy, up to O(1/V_J) clock discretization. At each fixed time its variance is O(1/V_J) by the summable autocovariances from the reverse-martingale proof. To get uniform convergence in probability, check finitely many equal-grid times and then use monotonicity of the quadratic variation, followed by a finer grid. The [martingale functional CLT](https://arxiv.org/abs/0712.1929) gives Brownian motion for the reversed process. The continuous limiting transformation B(t)↦B(1)−B(1−t) is again standard Brownian motion, so the increasing-index raw sums have the same limit. The uniform projection estimate transfers it to actual forward-prefix forecasts.

The same path convergence is asymptotically independent of a fixed initial binary block. Delete that fixed number of raw terms first; they have bounded L² maximal cost, and every remaining term depends only on the later bits. At deterministic growing prefixes of limiting energy α, the future forecast increments, viewed conditionally on the prefix, likewise converge in probability in law to a Brownian path of duration 1−α: the corresponding raw future terms are exactly independent of the known prefix, and the uniform comparison error goes to zero also in conditional probability by Markov's inequality. No claim of an almost-sure invariance principle is needed.
