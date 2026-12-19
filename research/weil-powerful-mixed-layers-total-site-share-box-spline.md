# The total site shares in the square/cube two-log regime have a box-spline law

In [the mixed-layer two-log limit](https://github.com/eliottcassidy2000/math/blob/e56f4e59d1a453873645ccf8a451d379003bbba6/research/hardy-mixed-square-cube-optimal-face-leading-constant.md), condition on the sitewise square-powerful product exceeding (T) and the cubic-powerful product exceeding (T^\lambda), (0<\lambda<1), in a fixed (k\)-site window. The two layer allocations are independent uniform simplexes. But observing the full square-powerful part at each site without remembering which layer produced it gives the **same-site sum** (Z=(1-\lambda)U+\lambda V) of those two allocations, not either simplex separately. Its density at (z\) on (z_j\ge0,\sum z_j=1), in the first (k-1) coordinate measure, is

    f_λ(z) = (k−1)!/[λ(1−λ)]^(k−1)
              · Σ_{S⊆[k]} (−1)^|S| (λ−Σ_{i∈S}z_i)₊^(k−1).
It remains independent of the two log overshoots. For triples and (\lambda=1/2), the chance that **all three complete sitewise parts** exceed (T^{1/6}) tends to **83/162**, versus **1/4** in the [square-only simplex law](https://github.com/eliottcassidy2000/math/blob/e489052ccd16ac9a603b34ed3229e8c22c45e16e/research/weil-erdos367-935-powerful-window-conditional-simplex.md). Both values refer to their respective conditional ensembles.

## Density from a clipped simplex

On the limiting log scale the exact-square layer totals (1-\lambda) and the cubic layer totals (\lambda). Put (w=\lambda V). If (z) is given, the admissible (w) have sum (\lambda) and satisfy (0\le w_i\le z_i) at each site. Before imposing the upper bounds the corresponding coordinate volume is (\lambda^{k-1}/(k-1)!). Inclusion–exclusion for the constraints (w_i\le z_i) replaces that volume by the same power with shifted capacities (\lambda-\sum_{i\in S}z_i), taking zero for negative capacities. Multiply by the two constant simplex densities ((k-1)!/\lambda^{k-1}) and ((k-1)!/(1-\lambda)^{k-1}). This proves the formula, whose knot hyperplanes are the subset-sum thresholds (\sum_{i\in S}z_i=\lambda). Independence of the overshoots survives the projection to Z.

## Exact triple integral

For (z_i\ge1/6), substitute (z_i=1/6+t_i/2) with (t) on the unit simplex. The density multiplier is 32, and the area in coordinate measure is (1/8). The subset expression averaged over this simplex is

    1/4 − 3 E[(1/3−t₁/2)₊²] + 3 E[(t₁/2−1/3)₊²].
The marginal (t_1) has density (2(1-t)) on ([0,1]). The expectation of the untruncated square is (1/24); its portion on (t>2/3) is (1/1944). Thus the probability is (4[1/4-3(1/24-2/1944)]=83/162). The transfer of the event uses continuity and the null boundary (z_i=1/6).

The observation matters: retaining both layers reveals two independent simplex allocations; adding them site by site raises the chance of a balanced sitewise outcome. This is a fixed-window natural-density statement, not a pointwise bound for Erdős #367/#935.
