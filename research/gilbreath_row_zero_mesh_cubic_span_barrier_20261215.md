# Coarse Gilbreath sweeps already pay a cubic span at depth zero

The [growing-depth construction](https://github.com/eliottcassidy2000/math/blob/7c995ff9f6cc7aa868bdbeb9bce04f9633430a34/research/nemenyi_gilbreath_actual_prime_coarse_mesh_growing_depth_20261215.md) asks how far the lower width can grow. This note gives a converse for the **unrestricted** distance sweep that cannot be improved by saving comparisons deeper in the array. It does not apply to nearby-only tests.

## A weighted Sidon bound

Let g₁,…,g_H be nonnegative real numbers. Suppose the absolute differences of all distinct named pairs lie in distinct mesh bins [jT,(j+1)T). The same proof works for the right-closed endpoint convention or for T-separated distances. Then
```
sum_i g_i ≥ (4/9 − O(H^(−1/2))) T H³.
```
This is a sum bound, not just a range bound. It uses the same short-difference resource as the [classical Erdős–Turán Sidon argument](https://www.renyi.hu/~p_erdos/1941-01.pdf), with a triangular smoothing kernel.

Set x_i=g_i/(TH²) and h=H^(−1/2). Replace each atom at x_i by the uniform distribution on [x_i,x_i+h], giving probability density f. For d_ij=|x_i−x_j| the overlap identity is
```
∫ f² = 1/(Hh) + 2/(H²h) sum_(i<j)(1−d_ij/h)_+.
```
There is at most one d_ij in each bin of length H^−2. The decreasing triangular weight gives sum ≤1+H²h/2 by comparing the left-endpoint sum with its integral. Consequently C:=1+1/(Hh)+2/(H²h) bounds the squared L² norm of f.

For any A>0, the mean μ of f obeys A−μ ≤ ∫(A−x)_+ f(x)dx ≤ sqrt(C A³/3), using nonnegative support and Cauchy–Schwarz. Choose A=4/(3C) to get μ≥4/(9C). The mean of the original atoms is μ−h/2, proving the claim. The constant is optimal for the continuous relaxation (a decreasing triangular density gives equality); no sharp discrete constant is asserted.

## Consequences for the actual primes

Use the normalized half-gaps between H+1 consecutive odd primes as the g_i. In a one-channel depth-zero sweep the weighted Sidon bound applies directly. For deeper sweeps the [dyadic bank](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) places edge (t,i,j) in channel v₂(j−i) modulo its channel count. Not all depth-zero edges share a channel, but the complete cross graph between even and odd depth-zero indices shares channel zero. Write u=floor(H/2), v=ceil(H/2), m=uv. Distinct bins are **necessary** for full named rank: two edges in the same channel and bin have identical threshold columns. So these m cross distances sum to at least T m(m−1)/2. In the other direction their sum is at most v sum_i g_i: each edge distance is at most the sum of its two endpoints, each of degree at most v. Hence
```
prime span = 2 sum_i g_i ≥ T m(m−1)/v = (1/8−o(1)) T H³.
```
The constant here is not the one-channel constant, and does not degrade with the number of other dyadic channels.

For H in the polylogarithmic range and starting primes in [X,2X], each of the H summations of consecutive prime gaps telescopes across starts. All endpoints are in [X,3X] for large X, so the sum of window spans is at most 2HX. Dividing by the necessary span and by the number of starting primes gives a passing fraction O(min(1, log X/(TH²))). In particular, positive-proportion success at mesh T=(log X)^β needs H=O((log X)^((1−β)/2)); if H grows faster, almost every start fails regardless of depth and regardless of how the sign words are counted. This is a ceiling for the full bank, not a matching prime construction.

The new [preassigned modular sweep](https://github.com/eliottcassidy2000/math/blob/30a35433fb2e93ae1ecb6e5342d300476f7ee755/research/weil_gilbreath_growing_depth_modular_sweep_and_affine_stencil_margin.md) has a separate deterministic budget. For a full named modular threshold sweep on [0,q), the same cross graph needs m distinct bins, so uv≤ceil(q/T), even before demanding a noise margin. Thus H=O(sqrt(q/T)+1): if q is near (log X)^α the modular width exponent cannot exceed (α−β)/2. In fact channel zero contains every opposite-parity edge **in every row**, so the left-hand side can be replaced by ∑_(0≤t≤D) floor((H−t)²/4). In the range D≤H/2 this yields H=O(sqrt(q/[T(D+1)])+1), with no logarithmic channel factor. The circular 4T margin used in the modular theorem gives the separate packing bound 4TN<q for N such residues. The cubic span assertion above is for the ordinary, not the modular, read.

The cubic order cannot be improved for arbitrary positive gap tapes at depth zero. As in the [guarded prime-run archive](https://github.com/eliottcassidy2000/math/blob/c2e07d50d7cab15b1a9e327eee9f17c17c33b683/research/gilbreath_one_actual_prime_run_threshold_sweep_full_edge_rank_20261215.md), choose an odd prime q between H and 2H and take g_i=T(1+2qi+(i² mod q)), 0≤i<H. Equal positive differences first force the same index span (the residual discrepancy is smaller than 2q), then modulo q force the same index sum and hence the same pair. The distances are distinct integral multiples of T, with total gap mass O(TH³). These numbers are not asserted to be consecutive prime gaps.

## Archive reuse

- [Box edits to fiber rank](https://github.com/eliottcassidy2000/translations/blob/main/gilbreath/box-edits-to-fiber-rank.md) suggests testing a compulsory smaller named row before estimating the whole system. Here row zero alone enforces the obstruction.
- [The dyadic prime-packet reserve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-prime-packet-bulk-and-short-cluster-reserve.md) uses a squared mass to price deviations not visible to a total. Here interval overlap gives the squared-density ledger, which upgrades range to mass.
- [Actual composite completions](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/actual-composite-completions-growing-target-frontier.md) separate sparse programmable interior witnesses from positive proportions and from the wall. The upper bound only governs the positive-proportion regime for the stated read.
