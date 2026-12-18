# Sharp nested constant for actual information loss

On a log span of length L>0, retain the lossless bottom bin and start with the whole span as one interval. Refine by inserting one cut at a time, never moving old cuts. Let F_n be the supremum over input priors of I(q;Y|Z_n), where Y|q is uniform on [0,q] and Z_n reports the bin under the resulting n-interval partition. Then
```
inf over nested schedules limsup_n e n F_n/L = 1/log 2.
```
The [previously attaining schedule](https://github.com/eliottcassidy2000/math/blob/a7873677822c958d2e2bcc5bd57aa79c54ea4d9a/research/gilbreath-nested-bank-worst-prior-information-loss.md) supplies the upper bound even as a limit. The lower bound below resolves the open universal comparison there. It uses actual information loss, not a requirement to reconstruct each suffix in KL, and does not assume longest-gap splitting.

## Many-wide-bin witness

Suppose the limsup is finite, say C, and normalize log lengths by L. For any c>C, eventually F_n≤Lc/(en). The [one-bin exact minimax](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md) is positive at every positive width and is asymptotically linear at zero. Thus the maximum normalized width tends to zero and is ≤C0/n, for a fixed C0. For any fixed x>c, there are only boundedly many bins of normalized width ≥x/n, uniformly in n.

Proof of the last assertion: suppose there are k such bins of actual log widths d_i, indexed from left to right. Put one input in each chosen bin, at physical coverage fraction α=1/e, with triangular weights p_i=2(k−i+1)/(k(k+1)), 1≤i≤k. From the [global output-bin identity](https://github.com/eliottcassidy2000/math/blob/ae260fbf9416924aeff9c3146d3e3681f6b751ad/research/gilbreath-output-log-bins-sharp-global-information-loss.md), the average row reconstruction divergence is Σ p_i (d_i/e+O_L(d_i²)), hence at least Lx/(en)−O_L(n^−2). In bin i, the selected deadline hits its own bin with probability O_L(d_i), and each later selected deadline hits it with probability at least e^(-L)d_i, after scaling q_min to 1. The row at its own bin is the only nonuniform component. Consequently its weighted contribution to the marginal KL correction is O_L(d_i p_i²/S_i), where S_i=Σ_(j≥i)p_j, by D≤χ² relative to the uniform bin. Unselected bins have zero penalty. As Σ p_i²/S_i≤4/(k+1), the total penalty is O_L(C0/(nk)). Thus F_n≥Lx/(en)−O_L(n^−2+1/(nk)), and the strict separation x>c forces a bound on k. No sorted-position regularity of the wide bins is used.

## Entropy of exceptional descendants

Let x>c, and choose 1<g<x/c. Divide insertion times into geometric blocks N, …, floor(gN)−1, with subsequent block beginning at floor(gN), starting N large enough. Consider a cut at time n in this block whose gap length ℓ in normalized coordinates exceeds x/n. Its ancestor in the partition at N has length >x/(gN). Since x/g>c, only boundedly many gaps of the partition at N can be such ancestors by the preceding witness. Each is O(1/N), so together they have mass O(1/N).

The entropy increment of a cut of relative ratio p in a gap of length ℓ is ℓ h(p), where h is binary entropy in nats. For one ancestor of length u, the sum of *all* increments in its subtree within the time block is u times the entropy of its final relative descendants. There are at most O(N) such descendants, so this sum is O(u log N). In particular the entropy cost of all oversized cuts in the block is O(log N/N). Geometric summation is finite. Every other cut contributes at most (x/n)log 2. Therefore the gap entropy H_n≤x log 2·log n+O(1). Conversely every gap length is ≤C0/n, so H_n≥log n−log C0. Thus x log 2≥1. Let x and c descend to C. The infinite-limsup case was automatic, so the proof is complete.

This isolates why exceptional long gaps cannot improve the actual-information optimum: they may exist at each budget, but subtrees grown from them carry too little *cumulative entropy*. It does not address arbitrary noninterval encoders or actual prime heights.
