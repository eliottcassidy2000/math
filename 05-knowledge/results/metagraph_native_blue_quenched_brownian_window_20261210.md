# A Brownian window for the native blue metagraph walk

Take the merged tournament metagraph on self-converse states with $n=2m+\epsilon$, $\epsilon\in\{0,1\}$. A step of the **native blue walk** chooses uniformly among blue incidences of the current state and follows the native opposite incidence. Multiple lines and the two incidences of a loop are retained. Start with the stationary law proportional to blue degree $B(T)$. Let $T_j$ be the successive states and $C(T)$ their cyclic-triangle counts.

**Result.** For any integer $\ell=\ell(m)\to\infty$ with $\ell=o(m)$, the interpolated paths
$$
X_m(t)=\frac{C(T_{\lfloor\ell t\rfloor})-C(T_0)}{\sqrt{(n-2)\ell}},
\qquad
Y_m(t)=\frac{m(m-1)}{m!}\,
       \frac{B(T_{\lfloor\ell t\rfloor})-B(T_0)}{\sqrt{(n-2)\ell}}
$$
converge jointly to $(W,W)$, the same standard Brownian motion on $[0,1]$ in both coordinates. It is independent of the limiting initial degree fluctuation $\sqrt{2m}(B(T_0)/m!-1)$. In fact the one-step standardized triangle increment, **conditional on the starting tournament**, is within expected Wasserstein distance $O(m^{-1/2})$ of a standard normal. This is not a claim about edit-cube dynamics, the simple metagraph, the mixing time, or the equilibrium time scale. It upgrades the [native single-line jump result](https://github.com/eliottcassidy2000/math/blob/a8a9d892ce3f1b398cec80763478f3f8261bd650/05-knowledge/results/metagraph_native_blue_line_degree_increment_20261210.md).

## 1. Starting places are nearly uniform on a typical board

Work in the uniform labeled model with a fixed reversing involution $\tau$ (the self-converse sector of [A000568](https://oeis.org/A000568)). A candidate frame specifies a pair order and the signs of its first-half representatives. Let $H_v$ count successful frames with first endpoint $v$, for any of the $2m$ noncentral vertices; in odd order the central vertex cannot start. Let $H=\sum_v H_v$. A frame pins $m$ independent bits, so every $H_v$ has mean $\mu=m!/(2m)$.

We first show
$$
\frac{\operatorname{Var}_0(H_v)}{\mu^2}=\frac1m+O(m^{-2}).
$$
For the second moment condition on one fixed successful frame starting at $v$. By relabeling take its pair order to be $1,\ldots,m$, all positive representatives. Transitivity on frames starting at $v$ identifies the pinned mean of $H_v/\mu$ with $\mathbb E_0H_v^2/\mu^2$. For the second frame fix its pair order $\pi$ starting at 1, and average over its fair representative signs $\sigma_i$, with $\sigma_1=1$. A step outside the pinned chain contributes relative factor 1. A common chain edge traversed in direction $d=\pm1$ relative to the first order contributes
$$
1+d(\sigma_i+\sigma_j)/2.
$$
Indeed both positive representatives read the pinned orientation, both negative representatives read its reverse, and mixed representatives read an unpinned fair bit. A repeated terminal label $m$ adds a factor $1+\sigma_m$; otherwise the terminal relative factor is 1. All constraints are on different pair sites and on one terminal site, so these factors multiply before sign averaging. These rules are identical in both parities.

Let $J$ be the number of common chain edges. For any specified $d$ of the $m-1$ chain edges, contraction gives probability at most $2^d/(m-1)_d$ of containing all of them in the second pair order. Indeed each specified segment contracts to a block, with at most two orientations, and the block containing 1 is first. If an edge set $F$ has fixed size $d\le4$, expansion of $2^J$ in edge-subset indicators gives
$$
\mathbb E[\,2^J\mathbf1_{\{F\ \mathrm{common}\}}]\le
\frac{4^d e^2}{(m-1)_d}.
$$
When the second order ends at $m$ as well, the contracted root block and terminal block are fixed at opposite ends unless the whole chain is contracted. With the last chain edge also forced, the same expansion then bounds $\mathbb E[2^J\mathbf1_{\{\pi_m=m,\ \pi_{m-1}=m-1\}}]=O(m^{-2})$. To see the latter, for $l$ additional specified edges and $1+l<m-1$, the summand is bounded by a constant times $2^l/[(m-1)l!(m-2-l)]$; split at $l=m/2$, and the entire-chain term is factorially small.

There are two first-order motifs: the first edge $1$–$2$ is common, or a two-edge chain wedge is common. If only the first motif occurs, the sole nonconstant term that survives sign averaging selects $\sigma_1$ on this edge, giving $1/2$. If only a wedge occurs, the sole such term selects the middle sign twice, giving $1/4$: its two traversals have the same direction relative to the first chain. Any other isolated non-anchored edge contributes no nonconstant term. The terminal sign can enter only if $m$ is last and its incident chain edge is common, an $O(m^{-2})$ event in the weighted estimate above. Intersections between two motifs have total $2^J$-weighted probability $O(m^{-2})$. In detail, two overlapping wedges require three edges and have $O(m)$ placements; disjoint wedges require four and have $O(m^2)$ placements. A root edge and wedge require either the single overlapping two-edge set or $O(m)$ three-edge sets. The sign-averaged factor and motif counts themselves are bounded by a constant times $2^J$ (the terminal factor is at most two). Thus retaining the first-order motif contributions gives the variance ratio
$$
\frac1{2(m-1)}+\frac{2m-5}{4(m-1)(m-2)}+O(m^{-2})
=\frac1m+O(m^{-2}).
$$
For the wedge count the wedge at the first vertex has one permitted block orientation, and each other wedge has two.

Conditionally on the board under the frame incidence law, the start has weights $H_v/H$. The marginal board law is the $H/m!$ tilt of the fixed-involution law. The signed score $R_v=\sum_{w\ne v}(\mathbf1_{v\to w}-\mathbf1_{w\to v})$ has variance $n-1$; at a noncentral vertex each incident arc belongs to a distinct reflection orbit. Set $x_v=(R_v-1)/\sqrt{n-2}$. For a native line starting at $v$, the triangle jump exactly equals $R_v-1$ regardless of the rest of its frame (the backbone divergence contributes one at the first vertex, minus one at the last). Comparing the score law weighted by $H_v/H$ to uniform vertex weights costs at most
$$
\sum_v |H_v/H-1/(2m)|\,|x_v|
$$
in Wasserstein distance: subtract the value at zero from each 1-Lipschitz test function. Its incidence-averaged cost is $O(m^{-1/2})$. Cancel the tilt against the denominator and use Cauchy–Schwarz on each product of $|x_v|$ with $|H_v-H/(2m)|$; the latter has $L^2$ norm $O(\mu m^{-1/2})$ by the rooted variance and Jensen.

## 2. A quenched normal score law

Let $F_T$ be the empirical CDF of the $2m$ values $x_v$ under uniform vertex weights. Let $F_0=\mathbb E_0F_T$, the CDF of a shifted sum of $n-1$ independent fair signs divided by $\sqrt{n-2}$. Then
$$
\operatorname{Var}_0(F_T(x))\ll m^{-1}e^{-c x^2}.
$$
To check this, distinct vertex pairs share at most two underlying edge-orbit bits in their stars. Conditional on those bits the two remaining star sums are independent. As the shared bits change, either conditional threshold probability varies by at most $O(m^{-1/2}e^{-c x^2})$: only boundedly many adjacent integer scores can cross the threshold. For the binomial local mass bound, split the score into two independent halves. At a specified score $s$, at least one half has absolute score $\ge |s|/2$; bound its tail by Chernoff and the other half's largest atom by $O(m^{-1/2})$. This gives the displayed covariance decay for distinct pairs. For the same pair or the same vertex use the bound $O(e^{-c x^2})$ from the individual score tails: there are only $O(m)$ such ordered pairs.

Integrate CDF differences to obtain
$$
\|W_1(F_T,F_0)\|_{L^2(\mathbb P_0)}
\le\int_{\mathbb R}\sqrt{\operatorname{Var}_0 F_T(x)}\,dx=O(m^{-1/2}).
$$
The shift and rescaling in $F_0$ change its normal approximation by $O(m^{-1/2})$, and the standard independent-sum Wasserstein bound (for example [Ross, Fundamentals of Stein's method](https://arxiv.org/abs/1109.1880)) gives $W_1(F_0,N(0,1))=O(m^{-1/2})$. The incidence tilt $H/m!$ has bounded $L^2$ norm by the [two-frame moments](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a), so the same expected approximation rate holds in the tilted law.

These arguments apply to the unlabeled native kernel: on rigid tournaments the reversing involution is unique and uniform native incidences coincide with the frame choice after forgetting labels. The nonrigid sector has exponentially small endpoint mass by the [native incidence transfer](https://github.com/eliottcassidy2000/math/blob/a8a9d892ce3f1b398cec80763478f3f8261bd650/05-knowledge/results/metagraph_native_blue_line_degree_increment_20261210.md); its standardized triangle jumps are bounded by $O(\sqrt m)$, so it cannot change the expected Wasserstein rate. This proves the conditional one-step statement.

## 3. Couple successive steps and transfer the degree process

Preserve the original native transition at every step and conditionally couple its standardized triangle jump to a fresh standard normal by one-dimensional quantile coupling. Lifting from a jump to the full next-state transition is possible by choosing conditional on the sampled jump. The fresh normal has standard normal conditional law given the previous path and all previous coupling randomness; therefore these normals are i.i.d. and independent of the initial board. The original walk stays stationary by reversibility of native incidences. Consequently for the first $\ell$ steps the expected sum of the absolute one-step coupling errors is $O(\ell/\sqrt m)$. Cumulative sums normalized by $\sqrt\ell$ stay within expected uniform path distance $O(\sqrt{\ell/m})$ of the Gaussian walk. Its linear interpolation converges to Brownian motion by scaling and continuity (equivalently the Gaussian case of Donsker's theorem). The independent initial Gaussian limit follows from the existing endpoint degree CLT.

For $Y_m$ use the [one-line $L^1$ comparison](https://github.com/eliottcassidy2000/math/blob/a8a9d892ce3f1b398cec80763478f3f8261bd650/05-knowledge/results/metagraph_native_blue_line_degree_increment_20261210.md): the unnormalized difference of triangle and factorial-rescaled degree jumps has expected absolute value $O(1)$. After the jump is divided by $\sqrt{n-2}$ and cumulated over $\ell$ steps, the same $O(\sqrt{\ell/m})$ bound applies. Thus both paths see the same Brownian motion. Here the formulas with floor denote the values at the time grid; interpolation is linear between them.

## Exact small-order replay and archive draws

Enumerating the $(m-1)!$ second pair orders with first label fixed, use a two-state sign transfer along the order with factors $1+d(\sigma_i+\sigma_j)/2$ on common edges and the stated terminal multiplier. In orders $m=6,8,10$, the exact dyadic-transfer rooted variance ratios are approximately $0.2354167,\ 0.1588077,\ 0.1202230$. The products by $m$ decrease toward the proved asymptotic constant 1; no finite-size Brownian approximation is inferred from them.

* [March's native-line triangle law](https://github.com/eliottcassidy2000/math/commit/12965f060df81a1fc5bcf025ed010098990c4551) supplies the pinned backbone statistic whose conditional distribution is at issue.
* [March's score-fiber audit](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4) motivates replacing full rooted path counts by a nearly uniform score sample only after proving a rooted moment bound.
* [The older renewal-block audit](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe) and the seminar's [first-label conditioning discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796934524630419) motivate checking the conditioned starting address separately before trying to iterate a one-step annealed law.
