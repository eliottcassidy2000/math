# Subquadratic raw edge queries cannot recover the leading node fluctuation

The [two-spine projection](hardy_two_spine_cut_triangle_variance_20261211.md) retains 9/16 of the leading Hamilton-path fluctuation using a quadratic number of aligned raw cut bits. Can an adaptive sampler get meaningful information using fewer queries? Not in the raw edge-bit model.

Let T be a uniformly random labeled tournament. The algorithm has independent private randomness and may adaptively request the direction of any edge, up to a deterministic budget q=o(N²). Put X=√N(H(T)/μ−1), μ=N!/2^(N−1). The conditional law of X given the whole transcript converges to the centered normal of variance 2 in **expected Kolmogorov distance**. In particular even the sign cannot be predicted with success asymptotically above one half. The theorem also holds for a genuinely uniform unmarked node with an independent uniform labeling, and if the transcript starts with the ordered vertex lists and path directions of one or two uniformly sampled Hamilton spines. A label chosen canonically from T is not independent side information. Queries are individual edges, not global rank or count oracles.

## 1. Even the adaptive quadratic predictor has vanishing variance

Use the [score-wedge projection](hardy_triangle_readout_after_tiling_self_averaging_20261211.md) to replace X by the normalized centered quadratic Q_N. Each monomial is the product of two adjacent edge signs with magnitude c_N=2√N/[N(N−1)].

Fix private randomness. At any realized transcript, the unqueried edges remain independent fair bits: a transcript fixes exactly the edges read on its deterministic path through the decision tree. Thus the conditional mean of Q_N is the sum of all fully revealed wedge terms. As a process that sum is a martingale. On revealing edge uv its increment is the fresh sign times c_N times (up to orientation convention) the difference of the currently accumulated revealed scores of u and v.

Let S_v be the current sum of revealed incident signs, with signs taken outward from v. Let M_v be the maximum absolute S_v ever attained and d_v the final query degree. The sequence of incident bits, in its own local query clock, is a fair walk stopped before N steps; extend it with independent fair signs. The fourth-moment maximal inequality gives E M_v⁴≤C N². Also Σ_v d_v²≤N Σ_v d_v≤2Nq deterministically. Orthogonality of the martingale increments and Cauchy–Schwarz over vertices and randomness give
```
E (E[Q_N | transcript])²
 ≤ C N^(−3) Σ_v E[d_v M_v²]
 ≤ C N^(−3) (2Nq)^(1/2) (C N³)^(1/2)
 = O(√q/N)=o(1).
```
This controls an arbitrary nonlinear strategy's adaptive bias, not only predetermined sampling.

## 2. The remaining posterior is still Gaussian

Conditional on the transcript, split Q_N into three terms by how many edges of a wedge are known. The fully revealed term is the conditional mean just bounded. The one-known term is a linear form in the untouched bits. Its conditional squared norm is at most C N^−3·N Σ_v S_v², by the same endpoint-score formula. At stopping, E Σ_v S_v² = 2 E(number of distinct queried edges) ≤ 2q: each reveal adds two to the predictable sum of squared-score increments. The one-known term thus vanishes in averaged L².

The zero-known term is a quadratic form in independent fair bits with an edge set fixed by the transcript. Its variance differs by O(q/N²) from the full variance, uniformly, because removing any one edge destroys at most 2N wedges. For any deterministic removed edge set of size at most q, the same Lindeberg argument as in the two-spine projection compares this residual form to its Gaussian counterpart with error O(N^−1) at each fixed frequency. The normalized Gaussian matrix has absolute row sums O(N^−1/2), so its variance and maximum-eigenvalue bound give a centered normal of variance 2. All bounds are uniform over removed edge sets. If uniform convergence of distribution functions failed, a contrary sequence of removed sets would still converge weakly to the continuous normal by these bounds. Hence the corresponding Kolmogorov convergence is uniform. The two vanishing terms change the conditional distribution functions by o(1) in expectation, using the normal's uniform continuity and conditional Markov's inequality. The L² Fourier remainder is negligible by the same argument.

## 3. Side information from directed spines

First work under the one- or two-spine marked law: fix the compatible path orders, so their O(N) specified arcs are deterministic and have maximum pinned degree at most four. Delete from Q_N any wedge involving a prescribed arc. As in the two-cut projection, the deleted quadratic terms have conditional L² norm O(N^−1/2), uniformly in the orders (both pinned terms are a small constant, singly pinned terms are a small linear form). Apply the proof to fresh queries on the remaining independent bits, with pinned queries answered for free. Even conditioning on the entire ordered paths is harmless under this model.

The H or H² size-tilt and unmarked stabilizer removals cost o(1) in total variation, before or after taking transcripts. Expected conditional Kolmogorov distance changes by O(TV) under changing the joint law of a transcript and target: for each transcript choose a rational threshold approaching its supremum, then bound the signed joint-event change and the change in the transcript marginal. Thus the conclusion transfers to sampling the spines from the uniform unmarked tournament. The Fourier remainder for the Hamilton count itself can instead be handled directly under that node law by transfer from the uniform labeled tournament.

This supplies a raw-query threshold: quadratic-order observations can retain a positive Gaussian signal, but no subquadratic adaptive raw sampler can, even with two spines already given. It does not preclude compressed global summaries computed by an oracle that itself reads many edges.
