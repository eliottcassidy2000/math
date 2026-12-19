# The optimized height transport has an exact quota-conditioning loss

The [source transport crosswalk](https://github.com/eliottcassidy2000/math/blob/d12730d2c9f627beb9ff2ddfd82c7762fa4da9c2/research/absolute-shtuka-source-height-transport-determinant-entropy.md) identifies one supported entropy maximization on a named matrix. For its ordinary **integer-quota** model there is an exact optimized gap and a sharp quota-dependent cap on that gap. This does not reconstruct the formal mixed-characteristic arithmetic inequality.

Let A be the matrix of nonnegative absolute magnitudes, with n rows and prescribed nonnegative integer column masses t_j summing to n. Assume feasible supported transports exist; discard columns of quota zero. Write
`
B = max_w Σ w_ij log A_ij − Σ w_ij log w_ij,
Z = [x_1^t_1 ... x_m^t_m] ∏_i Σ_j A_ij x_j.
`
Thus Z sums the weights of assignments meeting the exact quotas, and B optimizes over row marginals. If the rows independently use the unique maximizing probabilities W, and Q denotes the event that all quotas hold, then
`
B − log Z = −log Pr_W(Q).
`
In particular
`
0 ≤ B − log Z ≤ log(n^n/n!) + Σ_j log(t_j!/t_j^t_j).
`
The upper bound is sharp for every integer quota vector (take all A_ij=1), as is the lower bound (take supports that force the quotas).

## Exact evidence at the optimum

Delete any unsupported or forced-zero edge. The latter deletion does not affect Z because every quota assignment is a feasible integral transport. Each surviving edge is positive in the entropy maximizer: moving toward an interior positive feasible plan would otherwise gain the singular entropy increment. The objective is strictly concave on the feasible support. The first-order condition gives W_ij=A_ij exp(u_i+v_j) on its support, by the orthogonal complement of the constraints, even if the graph is disconnected. Consequently all quota assignments have the same multiplicative scaling factor exp(Σ_i u_i+Σ_j t_jv_j)=exp(−B) between their W-weights and A-weights. Summing gives the identity. For a connected-component partition, independent assignment and the exact event both factor over components, so the cap below can also be applied component by component with their own row counts and quotas.

## Why the factorial budget is sharp

Clone column j into t_j labeled copies, each with entries W_ij/t_j. The resulting n×n nonnegative matrix V is doubly stochastic. A quota-satisfying assignment has ∏ t_j! possible bijections to the clone labels, and every cloned matching pays the extra factor ∏ t_j^(−t_j). Therefore
`
per V = Pr_W(Q) · ∏_j (t_j!/t_j^t_j).
`
The [van der Waerden bound, via Gurvits’s capacity proof](https://arxiv.org/abs/math/0510452) is per V ≥ n!/n^n. In the all-ones case W_ij=t_j/n, the clone matrix is uniform and realizes equality. One quota of size n gives gap zero, whereas n unit quotas give the usual upper gap log(n^n/n!).

For the square ordinary source sector, restore the *original* signs only after this calculation. The optimized gap from the lattice bill splits exactly into
`
B−log|det A_signed| = −log Pr_W(Q) + log(Z/|det A_signed|).
`
The quota term has the sharp universal cap; the sign term is separate and can be arbitrarily large even for integral full-rank matrices (e.g. [[m,m−1],[m+1,m]], determinant 1, unsigned permanent 2m²−1). Thus the optimized transport controls a precise independence penalty, but cannot recover the determinant sign information or the source's real rank increments. Cloning is only a proof in the integer quota model and never a reselection of columns prime by prime.
