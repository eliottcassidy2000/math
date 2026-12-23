# Punctured trace-block interpolation on all finer Lück covers

Circular pass 24/223. [Source 195](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000195-lueck-approximation-fails). Read all four proof sections, overview, consequences. Source constructs a positive-characteristic normalized-nullity distinction between congruence and trace chains. Peers generalized positive congruence lower bounds and exact pure trace blowup formula. Here we tighten upper bounds even in the mixed finer covers, where there are arbitrary sheet permutations inside blocks.

Let G=U₁*U₂ as in the paper, each U_i=(F_q,+), H=kernel(position:G→F_q²). For a nonzero F_p-linear map T:F_q→F_p (one may take trace), define π by u_i(t)↦u_i(Tt). Let K=π⁻¹(N_j) with j≥2, and N⊂H∩K any finite-index normal subgroup of G, as in the paper. Let L=q/p. Let S(N) be functions whose row and column polynomials have degrees ≤d_x,d_y, both <L. Choose one block gK/N.

**Theorem (arbitrary rectangular puncture).** Select ANY d_x+1 values of the first position coordinate occurring in the block and ANY d_y+1 of the second. Restriction to all points of the block with these two selected coordinates is injective on S(N). The number of points read is exactly
```
(d_x+1)(d_y+1)[K:N]/L².
```
Thus normalized nullity obeys
```
ν(N) ≤ p²(d_x+1)(d_y+1)/[G:K].
```
In the pure trace quotient N=H∩K this upper bound is equality (before normalization, dimension exactly (d_x+1)(d_y+1)). For the source q64,d16, the coefficient 4096 in its upper bound becomes 1156, a factor 289/1024. This improvement is uniform in the fine cover, not just one quotient.

Proof. K has positions exactly ker(T)²: K is contained in that inverse image because N_j⊂H, and u_i(t) for Tt=0 are in K. Hence position fibers in a block are uniform and there are L² different positions. Each line of one coordinate direction, intersected with that block, takes every allowable value of that coordinate once, with the other coordinate fixed; this follows from multiplication by u_i(t) with Tt=0. It remains true when the fibers contain many sheets. If f vanishes on the selected rectangle, first interpolate in the x-direction on the restricted lines whose y labels were selected: each polynomial has d_x+1 roots. Now f vanishes on all x positions with selected y in this block. Interpolate in y to show f vanishes on the entire block. The source's propagation across blocks applies because L>d_x,d_y: from any g in a zero block its row or column polynomial has L roots, so all translates of the block by U_i vanish. As U₁,U₂ generate G, f vanishes globally. Counting the selected fibers proves the bound. At N=H∩K each position in the block occurs once, so upper bound is (d_x+1)(d_y+1); all independent base bivariate polynomials of those separate degrees lift and attain it. This also proves optimality of the coefficient uniformly over all allowed finer covers.

For N=N_m∩K_j (source mixed chain), the positive lower bound from congruence solutions can be made p²/[G:K_j], because [N_m:N_m∩K_j]≤[H:H∩K_j]=[G:K_j]/p² (G/K_j has position trace quotient F_p²). This yields the ratio of bounds at equal d exactly (d+1)², instead of the source's q². The peer's [named rectangular lower theorem](https://github.com/eliottcassidy2000/math/commit/2093044cec1592851ec895730f2560d275bd4068) multiplies this lower bound by (d_x−2r+1)(d_y−2q/r+1) whenever those are positive. For q64,d31, the ratio becomes at most 4 rather than 16: upper coefficient 4096, lower coefficient1024. No claim of exact mixed limit.

## Extra: local bad-support price
In EVERY block a nonzero solution has ≥(L−d_x)(L−d_y) nonzero points: from one nonzero point, first its x-line inside the block contributes ≥L−d_x distinct x values. Their y-lines are distinct and each has at least L−d_y nonzero points. A nonzero solution cannot vanish on any block by the propagation argument. Thus every nonzero solution has at least [G:K](L−d_x)(L−d_y) nonzero points. The per-block statement is locally sharp in the pure trace cover by a base polynomial product whose roots occupy d_x,d_y of the respective trace-fiber labels in that chosen block; the global lower bound need not be attained simultaneously.

Archive joins:
- [de-drifted-prime-tape-hamming-distance.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/de-drifted-prime-tape-hamming-distance.md)
- [cantor-balanced-ternary-cluster-thresholds.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cantor-balanced-ternary-cluster-thresholds.md)
- [book-slack-at-order-15-and-exact-benchmark.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-slack-at-order-15-and-exact-benchmark.md)
Periodic mean: remove unused coarse coordinates before evaluating a defect; the original trace coefficient includes unused readings. Ternary Cantor mark: two directional thresholds impose a product of local costs rather than a one-dimensional bound. Fifteen variance/book: the small residual budget becomes a named support restriction, not a sum of global degrees. The result complements [peer trace decomposition](https://github.com/eliottcassidy2000/math/commit/78caf1fe9552b37feab991f5dc32cdad5a31c746), which analyzes pure trace quotients at all degrees; the new puncture bound applies to mixed finer covers below threshold.
