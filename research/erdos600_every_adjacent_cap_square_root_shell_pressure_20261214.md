# Every adjacent gap in Erdős #600 has nonsummable square-root shell pressure

For fixed b≥1 put
```
a(n)=F_b(n)/n²,
r(n)=(F_(b+1)(n)−F_b(n))/F_b(n),
h_j=max {r(n): 2^j≤n≤2^(j+1)}.
```
Then **Σ_j √h_j diverges**. More quantitatively, the sum through J dominates c_b log(1/a(2^(J+1)))−O_b(1). In particular for every ε>0 there are arbitrarily large n at which the adjacent-cap gap is at least
```
c F_b(n)/[(log n)² (log log n)^(2+ε)].
```
And that conclusion holds at a comparable scale throughout Ω(n/[(log n)²(log log n)^(2+ε)]) consecutive orders starting at each such n. For b=1 the [exact dyadic method](https://github.com/eliottcassidy2000/math/blob/304f844d5a14aa5c730690939f9a075d89802a53/research/erdos600_long_gap_windows_and_partial_blowup_envelope_20261214.md) already yields a stronger first-gap statement. The new point is uniformity over **every individual adjacent pair**, not just b→2b. [The pointwise conjecture](https://conjectures.io/problems/erdos600-erdos-600-parts-i) remains open.

## Balance the cloning loss against the measured gap

Use the [adjacent-cap fractional-clone inequality](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md). For m+k=n with p=k/m≤1/2 it gives
```
(1+r(n)) a(n) ≥ (1−C_b(p²+p/m)) a(m).
```
The loss is quadratic because an edge must have at least two cloned witnesses before needing a repair; the repaired graph keeps entire surviving triangle blocks.

Fix a shell [M,2M], M=2^j, with maximum relative gap h=h_j. If h is sufficiently small and M is large, choose p₀=max(√h,M^(−1/2)). Traverse the shell with steps of size ceil(p₀M), except that the last step stops exactly at 2M. The number of steps is ≤1/p₀+1 and each actual fraction p is ≤2p₀. On each step, taking logarithms bounds the decrease in log a by O_b(p₀²+p₀/M+h). Across the shell this is
```
log(a(M)/a(2M)) ≤ O_b(p₀ + h/p₀ + 1/M)
                ≤ O_b(√h + M^(−1/2)).
```
If h is not small, use F_b(2M)≥F_b(M), so the log loss is at most log 4, absorbed by O_b(√h). Summing over shells telescopes the left side, and the rounding errors Σ M^(−1/2) converge. The fixed-cap triangle-removal estimate a(n)→0 proves the divergence. This use of scale is adaptive: many steps would charge the relative gaps too often, while few steps would accumulate the squared clone loss.

## Extract and spread the local peaks

For j large, u_j=1/[j(log j)^(1+ε/2)] is summable. If √h_j were eventually less than u_j, the shell pressure would be summable, a contradiction. Pick n attaining h_j on each of the infinitely many exceptional shells. Replacing j by the comparable log n gives the displayed lower bound.

As in the [consecutive first-gap windows](https://github.com/eliottcassidy2000/math/blob/304f844d5a14aa5c730690939f9a075d89802a53/research/erdos600_long_gap_windows_and_partial_blowup_envelope_20261214.md), F_(b+1) is nondecreasing and F_b(n+s)≤(n+s)_3 F_b(n)/(n)_3 by sample-and-retain of named triangles. For s≤n/10 the ratio minus one is at most 8s/n at large n. Hence g(n+s)≥g(n)−8(s/n)F_b(n), which preserves at least half the asserted peak lower bound for a fixed small constant times n/[(log n)²(log log n)^(2+ε)] consecutive steps.

The [rooted size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) motivates using the named witnesses as the state. Here the clone loss is a joint two-witness event, while propagation uses a single named triangle for each old edge. The [one-sided spectral barrier](https://github.com/eliottcassidy2000/math/blob/03d20d76fcd6e1695fa0b314240cf1fed240cbc7/research/erdos600_clone_delete_one_sided_spectral_and_parity_barrier_20261214.md) addresses a different, fixed-order surgery and is not bypassed at an individual exceptional order.
