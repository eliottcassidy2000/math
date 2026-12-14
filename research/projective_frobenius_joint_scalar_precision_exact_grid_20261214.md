# Joint scalar and jet precision: the last holes disappear by coefficient three

Use the [principal-unit frame setting](https://github.com/eliottcassidy2000/math/blob/4d1eceeb00b24b8460ed611f698f35b85999ebe4/research/projective_frobenius_normal_frame_precision_grid_jump_20261214.md) over F_q, q=p^f, relative degree D=p^a, with rational sites reserved. Now allow a subgroup of scalars of order c|q−1 while retaining the jet mod (z−1)^k. The orbit sizes are c W_j in height j≥2, with W_j=q^max(0,j−k) p^ceil(log_p min(j,k)). The scalar action multiplies by c because its intersection with the principal-unit action in every nonzero layer is trivial.

- At k=1 the size grid is c q times the (D−1)-digit base-q numbers with every digit ≤(q−1)/c.
- At k=2 the grid is c p times the (D−1)-digit base-q numbers with every digit ≤q(q−1)/(cp), when that digit cap is less than q−1. Otherwise every multiple of cp between zero and q^D−q occurs. The criterion for the latter regime is cp≤q. If D=2 there is only one digit and no internal holes in either case.
- At every k≥3 all multiples of cp between zero and q^D−q occur, whatever scalar subgroup is allowed.

The first two assertions follow from the respective denominations c q·q^i and c p·q^i with constant stock per digit. When stock is at least q−1, the denomination list satisfies the complete-stock inequality. At k≥3, divide weights by c. For q>2 and j≥3 we have W_j≤q^(j−2): use p^ceil(log_p m)≤q^(m−2) for m≥3, which follows from m≤p^(m−2) except p=2,m=3, where q≥4 handles it. Earlier layers supply normalized mass (q^(j−1)−q)/c≥q+…+q^(j−2), hence at least W_j. At j=2 the normalized denomination is p. For q=2, c=1 and the previous binary proof applies. This proves completeness.

## Sharp carry budgets

When the grid is full, use the [fixed-frame minimax selector](https://github.com/eliottcassidy2000/math/blob/04ee94c4c080e512f483082bc2b3c2c8181d2a9a/research/projective_frobenius_coherent_minimax_bank_walk_20261214.md) with the grid step h=cq at k=1 or h=cp at k≥2. The full-range cost is exactly 2c W_D−h; all prefix optima follow too. For the capped-digit regimes, digits are forced, and an increasing order within each denomination realizes the least possible cost at each carry. The last (largest) carry adds c W_D points and drops q^(D−1)−q. Hence the worst edit is c W_D+q^(D−1)−q and the largest size gap is c W_D−q^(D−1)+q.

For F₄, D=4 and the full scalar group (c=3), the size digits at precision two are in {0,1,2} and the gap between sizes 60 and 96 is 36. At precision three all multiples of six occur. Worst edit costs at precisions 1–4 are 252, 156, 90, 18. In contrast, with scalars fixed at precision two all multiples of two already occur. So the scalar mark is an independent axis, not a substitute for another jet coefficient.

The standalone replay compares exact subset-sum bitsets of all orbit stocks with the claimed grids, for every scalar subgroup and precision across seven towers.
