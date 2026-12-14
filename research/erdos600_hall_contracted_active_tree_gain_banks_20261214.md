# Contracted active trees give small joint gain banks for the Hall decoder

In the finite two-parent Hall leakage model put
\[
h=\min_{x\ne0}\frac{\sum_e |\sum_v c_{ev}x_v|}{\sum_v|x_v|},
\]
with positive rational coefficients on present parents. Unary rows are allowed. Suppose \(k\) marked two-parent rows can be removed to admit a positive magnitude gauge, and \(t\) marked parent vertices can be removed to make the two-parent graph bipartite. These are marks for an algorithm, not rows removed from the objective.

**Claim.** The exact optimum and a minimizer are recoverable in
\[
2^{O(k\log(k+2)+t\log(k+2))}\operatorname{poly}(n,m,\text{input bits}).
\]
The earlier [marked decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md) allowed the full \(1+2\cdot3^k\) alphabet independently at each marked parent. Here each min-cut only uses one joint bank of at most \(2k+3\) signed labels, including zero. Use the better enumeration for the given \(k,t\); in particular the earlier one is cheaper for small \(t\). For \(t=0\) a direct linear program works with no gain marks: switch one bipartition, replace all variables by their magnitudes (which cannot increase the numerator), normalize their nonnegative sum to one, and put an epigraph variable on each absolute value.

## Contract before taking products

Set \(x_v=\mu_v y_v\) using the gauge for the unmarked rows. Write \(r_i>0\) for the transformed magnitude ratio of marked row \(i\) in a fixed orientation. The denominator now uses the weights \(\mu_v\). The [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) applies unchanged: the weighted normalization is still a single affine equation in each input-sign chamber.

Pick an active tree of an optimizer. **Contract only its unmarked edges**, not whole components of the input graph. Magnitudes are constant along each contracted edge. The result is a tree on \(j+1\) vertices with \(j\le k\) edges carrying distinct row IDs. Root it, normalize its root magnitude to one, and label every nonroot vertex by the row ID of its incoming edge. The vertex magnitudes are path products with \(r_i\) or \(r_i^{-1}\) according to the orientation on that edge. For this single tree the entire optimizer, including outside its support, uses at most \(2(j+1)+1\) distinct signed labels. We do not have to enforce that labels on the physical graph realize the abstract tree: searching extra feasible real assignments cannot improve the true optimum.

Enumerate the subset of row IDs, the rooted tree on those IDs plus the distinguished root, and one direction bit per selected row. This takes at most
\[
1+\sum_{j=1}^k {k\choose j}2^j(j+1)^{j-1}
\]
banks (Cayley's count, with the root fixed), regardless of the size or prime inventory of the gains. For each bank enumerate the chosen labels on the \(t\) marked parents. After switching the unmarked bipartition, the remaining pair terms are Monge absolute differences on an ordered alphabet. Rows meeting marked parents yield unaries or constants, *including rows marked for their gains*. Subtract the trial ratio times the weighted norm as unary costs and use the [same exact min-cut and rational separation test](https://github.com/eliottcassidy2000/math/blob/659889c6edc6286bf7d688215209d0616d374408/research/erdos600_hall_sparse_unequal_exit_min_cut_gain_alphabet_20261214.md). Path products have polynomial bit length since each input row ID is used at most once. Every bank therefore has polynomial overhead and the claimed time follows.

A gain-marked row can also pay a parity defect without deleting its objective term. If the chosen gain marks and an extra set of \(s\) parents leave a bipartite graph after both deletions, add to the fixed parents one endpoint of each gain-marked row not already met. The min-cuts above then use at most \(s+k\) fixed parents. Every one of those row terms is still evaluated exactly as a unary or a constant. Any vertex cover of the residual parity-breaking rows suffices for this step.

## The number of occupied magnitudes can really be \(k+1\)

Use a path on vertices \(0,\ldots,k\). Each link has a good row \(x_{i-1}+x_i\) and a marked row \(M(2x_{i-1}+x_i)\). The good rows admit the trivial gauge. Put \(w_i=(-2)^i\) and \(B_i x=2x_{i-1}+x_i\). On the unit \(\ell^1\) sphere, take \(y=x_0w\). The recurrence for \(x-y\) gives
\[
\|x-y\|_1\le(2^k-1)\|Bx\|_1.
\]
Normalizing \(y\) changes this bound by at most a factor of two for the distance to one of \(\pm w/\|w\|_1\), also if \(y=0\). The good-row objective is \(2\)-Lipschitz in the \(\ell^1\) norm. Thus \(M>4(2^k-1)\) forces every minimizer to be in the kernel of \(B\), since outside it the marked charge strictly exceeds any potential good-row saving. Both minimizing vectors use all \(k+1\) different magnitudes. This is sharp for joint occupied magnitudes, not a lower bound on algorithm runtime or on the number of candidate banks.

Exact finite check: on 600 generated multigraphs (3–6 parents, up to four marked rows, gains from coefficients 1–4), all 18,537 enumerated nontrivial candidate trees had their magnitudes in a single generated bank. The check used integer exponents of 2 and 3, not floating-point equality. The proof allows arbitrary rational gains.

The atlas analogy is [joint switching legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/switching-cut-legality/all-fixed-hubs.md) in the limited sense that a marked boundary must be tested jointly. Here the joint mark that survives compression is the rooted tree of occupied gain levels. This is an exact finite decoder improvement; the [pointwise Erdős #600(i) gap](https://conjectures.io/problems/erdos600-erdos-600-parts-i) is still open.
