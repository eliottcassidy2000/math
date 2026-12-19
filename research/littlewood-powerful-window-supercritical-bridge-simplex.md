# Above the sliding-tableau boundary, the bridge windows take over

Let m aligned length-k windows (m,k≥2) be tested at T, and all intermediate windows in gap i be tested at c_i T^(1+a_i), i=0,…,m−2. Suppose all a_i>0 and A=Σ a_i>1. Then the simultaneous natural density is asymptotic to

    H_G · E_Q sqrt(∏(M_i/c_i)) · 2^(−(m−1)) · V
        · T^(-(m−1+A)/2) (log T)^(m−1).

G consists of the 2m−2 bridge endpoint sites, namely the last site of each block except the last and the first site of each block except the first. H_G is their normalized Euler factor and Q their prime-by-prime half tilt retaining the remaining integer marks. M_i is the minimum product of those frozen marks over the intermediate windows in gap i, as in [the critical kernel](https://github.com/eliottcassidy2000/math/blob/3e5a10c910e7154bcf7acb4ecd84e3e536b0661f/research/littlewood-powerful-window-multiblock-critical-uplift-gamma.md). V is a clipped-simplex volume defined below. This separates the supercritical regime from the boundary A=1, which has the same limiting power of T but no logarithm and a different normal law.

## Why the minimum is bridge-determined

Choose any fixed shift j∈{1,…,k−1} in each gap, using the same shift throughout. The chosen bridge windows are disjoint, missing only the first j sites of the first block and the last k−j sites of the last block. Their lower bounds sum to m−1+A, so no feasible cover has smaller total. At equality every one of these tests must be tight for every choice of common j, and the missing sites must have zero weight. Varying j forces first and last blocks to have only their inner endpoint nonzero. For adjacent j, equality subtracts to show that the share at the (j+1)-st site of block i equals that at the same site in block i+1. Since the first block's interior shares are zero, all block interior shares are zero. Thus only G can grow, and bridge i has fixed total share 1+a_i.

Write x_i,y_i for first and last endpoint shares, with x_0=y_(m−1)=0, and v_i=x_i+y_i−1. With partial uplift A_i=a_0+…+a_(i−1) and A_0=0, the equations become

    Σ v_i = A−1,                  v_i≥0,
    x_i = A_i − Σ_(h<i) v_h,      y_i = 1+v_i−x_i.

Let V be the volume of these v-vectors in coordinates v_0,…,v_(m−2), imposing x_i,y_i≥0. The bridge split coordinates x_1,…,x_(m−1) give the same volume by a triangular determinant of absolute value one. It is positive: first take v_i=(A−1)a_i/A for i<m−1 and v_(m−1)=0, so interior x_i=A_i/A and y_i>0. Move a sufficiently small amount from v_0 to v_(m−1)>0 to make all aligned inequalities strict while retaining positivity on every site in G. Thus all and only the bridge rows are tight everywhere and d=m−1.

## Constant and near-boundary simplification

In the continuous log-square measure of the [boundary-face theorem](https://github.com/eliottcassidy2000/math/blob/5cd54693ea3385c403a5d7b8c4a6888a5763ce2e/research/littlewood-powerful-window-boundary-face-tilted-constant.md), use for each disjoint G-pair its first endpoint log and the sum of the two endpoint logs, with Jacobian one. The rescaled split variables contribute V(log T)^(m−1). The pair sums impose independent excesses above log(c_i/M_i), contributing 2^(−1)√(M_i/c_i) each after normalization of the two carriers. Taking the positive discrete tilt expectation gives the displayed constant. The fixed c_i are translations of the active transverse inequalities; an overall sufficiently large fixed shift in G dominates these uniformly, as in the critical proof.

If A−1≤min(a_0,a_(m−2)), the nonnegativity inequalities cut *none* of the v-simplex: A_i≥A−1 for internal i≥1, and A_i≤1 through i=m−2. Hence V=(A−1)^(m−1)/(m−1)!. It is the two outer uplifts, not the smallest interior uplift, that control this first supercritical segment. The resulting vanishing coefficient at A↓1 agrees with the high-multiplier coefficient of the critical Gamma integral, but this comparison of constants does not interchange moving thresholds with the density limit.
