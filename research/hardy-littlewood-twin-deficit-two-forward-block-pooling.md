# One pooled off-diagonal four-prime count per scale suffices for the twin deficit

Let (s=2C_2) be the twin-prime constant in the counting asymptotic. Let (A_j) count twin starts in (I_j=(2^j,2^{j+1}]), and (b_j=s\int_{I_j}dt/(\log t)^2). Define (x_j=A_j/b_j). The standard two-form sieve gives (0\le x_j\le K) for all sufficiently large (j); only this upper bound is needed below. See the uniform prime-tuple upper sieve cited in [the parallel-shift reduction](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md).

**Equivalent open estimate.** If (Q_j) counts quadruples ((p,p+2,q,q+2)) with twin starts (p\in I_j) and (q\in I_{j+1}\cup I_{j+2}), then
```
Q_j = (1+o(1)) b_j (b_{j+1}+b_{j+2})
```
is equivalent to the twin-prime asymptotic, and hence implies the triangle deficit through its exact twin-count reduction. It is one off-diagonal total per scale. It requires neither same-block products, separate estimates in the two future blocks, a signed cancellation, nor an estimate at any prescribed separation. The prime asymptotic for this total is not proved here.

**Proof.** The asserted estimate is equivalent to
```
x_j (a_j x_{j+1}+(1-a_j)x_{j+2}) = 1+o(1),
a_j = b_{j+1}/(b_{j+1}+b_{j+2}) → 1/3.
```
The upper bound (K) and this identity bound (x_j) away from zero eventually. Set (m=\liminf x_j>0), (M=\limsup x_j<\infty). On a subsequence with (x_j\to M) the future weighted mean tends to (1/M), which is at least (m). On a subsequence with (x_j\to m) the mean tends to (1/m\le M). Thus (mM=1). Along the first subsequence both future coordinates tend to (m), since the mean tends to (m) and neither coefficient vanishes. Applying the identity one step later, the future mean now tends to (M), forcing both its coordinates to tend to (M). The shared coordinate (x_{j+2}) therefore has both limits, giving (m=M=1).

To recover counts at **every** endpoint, and not just dyadic ones, require this estimate for each fixed (u\in[1,2)) in a dense set, on blocks ((u2^j,u2^{j+1}]); no uniformity in (u) is needed. Run the proof for each such (u), then sum the block estimates to get the cumulative asymptotic along (u2^j) (the bounded initial segment contributes negligibly). Monotonicity and finite multiplicative meshes from the dense set squeeze all intervening endpoints. Thus for the claimed equivalence the estimate is understood on this dense collection of dyadic grids; on one grid alone the conclusion is convergence of its block masses and endpoints. The reverse implication is immediate by subtracting the cumulative asymptotic at the endpoints.

**Why two future blocks?** An adjacent-block-only estimate gives (x_jx_{j+1}\to1), which accepts every artificial alternating intensity (r,r^{-1}\) with (r>0). More generally, in the exact positive-variable model (x_ix_j=1) on graph edges, logs satisfy (y_i+y_j=0); bipartite components admit a sign-flip mode and odd cycles remove it. The pooled test uses the same triangle ((j,j+1,j+2)) but never estimates its edges separately. Positivity propagates near-extremes until the shared coordinate is forced to have incompatible values. This is the multiplicative counterpart of the [directed window triangle detector](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md); it is not a transfer of that recovery theorem to primes.
