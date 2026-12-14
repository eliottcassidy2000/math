# Sparse Hall leakage is tractable after marking an odd-cycle transversal

The [one-rail MaxCut encoding](https://github.com/eliottcassidy2000/math/blob/e2c9c1f84f5df468e24ae5496a48f6169824b3bb/research/erdos600_hall_sparse_maxcut_polynomial_bit_np_complete_20261214.md) shows that counting parents per exit does not by itself make exact decoding tractable. For **equal weights at each two-parent exit**, there is nevertheless an exact algorithm using \(O(3^k(n+1))\) minimum s–t cuts, with polynomial-sized networks, given a set of k parent vertices whose removal makes the shared-exit graph bipartite. Here n is the parent count. The algorithm uses the actual exit incidence, not the maximum number of zeros possible on a return tree.

Allow arbitrary nonnegative rational one-parent costs \(\ell_v\), and any nonnegative rational coefficient \(c_{uv}\) common to the two contributions at an exit. Combine parallel exits by adding their weights. By the [signed layer formula](https://github.com/eliottcassidy2000/math/blob/6a74f48998a912e55d52afa048ec1991189adbec/research/erdos600_hall_sparse_exit_signed_boundary_frustration_20261214.md), the optimum leakage ratio is the minimum of
$$
J(x)/|\operatorname{supp}x|,\qquad
J(x)=\sum_v \ell_v|x_v|+\sum_{uv}c_{uv}|x_u+x_v|,
$$
over nonzero \(x_v\in\{-1,0,1\}\). The same layer proof includes one-parent costs because these integrate their occupied-site indicators.

**Fix the exceptional register.** Enumerate the \(3^k\) assignments on the marked set; if no free assignment can yield nonzero support, discard that chamber. Switch signs on one bipartition class of the unmarked graph, writing \(y_v=\pm x_v\). Every edge wholly outside the marked set now has cost \(c_{uv}|y_u-y_v|\). An edge to a fixed marked vertex contributes only a unary cost; edges with both ends fixed give constants. For any rational \(\lambda\), the objective \(J-\lambda|\operatorname{supp}x|\) therefore consists of ordered-label absolute differences and completely arbitrary unaries. It is minimized by one cut:
- Encode \(y_v\) by the two threshold bits \(1_{\{y_v\ge0\}},1_{\{y_v\ge1\}}\), imposing their nesting with a sufficiently large directed capacity.
- The absolute difference is the sum of the binary differences at the two thresholds, represented by a cut edge at each level.
- Every unary on the three labels is a constant plus a linear combination of the two bits; signs of those coefficients determine the terminal capacities. The fixed support count contributes another constant.

**Find the exact ratio, not a numerical approximation.** In a feasible chamber start with the ratio of any nonzero admissible assignment. If the minimum cut objective is zero, this ratio is optimal. If it is negative, the minimizing assignment is nonzero, and updating \(\lambda\) to its ratio strictly decreases \(\lambda\). At consecutive steps with negative minima, the minimizing support size cannot increase when \(\lambda\) decreases, by adding the two optimality inequalities. If the sizes agree, their costs agree too, and the next update would be unchanged, contradicting negativity at the new ratio. Thus there are at most \(n+1\) cuts per chamber. All capacities use exact rational data with polynomial bit size because every tested ratio is the cost of a signed indicator divided by an integer at most n. Minimize over chambers; the desired full amplification is one over the inside coefficient plus this ratio.

**Unequal weights when k=0.** On a bipartite shared-exit graph, a common alternating sign attains the reverse triangle lower bound on every row for *any prescribed magnitudes*. With unequal positive coefficients \(p_{uv},q_{uv}\), an exact polynomial-sized linear program minimizes \(\sum\ell_v b_v+\sum c^{\rm aux}_{uv}\) subject to \(\sum b_v=1\), \(b_v\ge0\), and \(c^{\rm aux}_{uv}\ge\pm(p_{uv}b_u-q_{uv}b_v)\). A magnitude gauge is not needed even if even cycles fail to balance. This unequal-weight LP does not claim the same parameterized bound for k>0.

The complexity bounds concern the compact sparse Hall exit system, not explicitly expanded realizing trees or the Erdős #600 extremal gap.
