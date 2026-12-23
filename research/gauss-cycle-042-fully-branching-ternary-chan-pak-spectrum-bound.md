# Fully branching ternary tournaments still have a sparse Hamiltonian-value spectrum

Cycle 57/223, 000042 (source protocol excluded; manifest title only). The [single-spine obstruction](https://github.com/eliottcassidy2000/math/commit/39a3bb72d57f6de040f8af189b0be921788b9652) prompted testing all branching cyclic-triangle trees, not merely single-active-module words.

## Exact full triangle composition
Let P_i(r) count ordered r-path covers of three arbitrary nonempty tournaments i=A,B,C. Form the directed triangle lexicographic substitution. Any Hamiltonian path spells a sequence of nonempty monochromatic runs, and distinct successive block labels must follow the cyclic order. Thus
H=Σ_(r≥1) [3 P_A(r)P_B(r)P_C(r)
 +Σ_i P_i(r+1) Π_(j≠i)P_j(r)
 +Σ_(i cyclic) P_i(r+1)P_(i+1)(r+1)P_(i+2)(r)].
Every term is an actual disjoint family of run words; covers are ordered by run appearance. This is a positive exact expression even when all three blocks are nontransitive. It gives 2+(2^a−1)(2^b−1) for two transitive shores and one singleton, and the previous spine operator for two singleton shores.

For n_i=|i|, h_i=H(i), cutting a Hamiltonian path gives P_i(2)≥(n_i−1)h_i. Keep r=1 terms and the all-double r=2 term. Put x_i=n_i−1. This yields
H≥h_A h_B h_C L(n_A,n_B,n_C),
L=3+Σ x_i+Σ_(i<j)x_i x_j+3x_Ax_Bx_C
 = n_A n_B n_C+2+2x_Ax_Bx_C.
In particular L≥n_A+n_B+n_C.

## Uniform branching lower bound
For a cyclic-triangle tree with t internal nodes and n=2t+1 leaves, first the product ∏_(internal v)n_v of subtree sizes is ≥3^(3t/2)/sqrt(n), by induction and AM–GM on the three child leaf counts (equality on complete balanced ternary trees). But the positive run formula gives a substantially stronger bound:
                         H≥ (25/3)^t / n.
Indeed it suffices to prove L(n_A,n_B,n_C)·(n_A+n_B+n_C)/(n_A n_B n_C)≥25/3 for odd positive child sizes. If all are 1 the ratio is9. With exactly one nontrivial child a≥3 it is (a+2)^2/a=a+4+4/a, minimized on the odd allowed values at a=3 giving 25/3. If exactly two nontrivial children a,b≥3, the ratio is (ab+2)(a+b+1)/(ab); at a=b=3 it is77/9, otherwise ≥9 by the lower bound a+b+1. If all three are ≥3, it is ≥n≥9. Now induction multiplies the three child bounds and this inequality. No assertion of optimal asymptotic base is needed.

## Consequence for Chan–Pak
The number of pure cyclic ternary tournament types at t internal nodes is at most the ordinary cyclically ordered ternary tree count a_t. By [exact tree singularity](https://github.com/eliottcassidy2000/math/commit/400887ef81e23ba5abf06b2381aa6d3318fee27e), a_t=Θ(λ^t t^(−3/2)), λ≈3.2871120556. Therefore the number of distinct H values ≤X carried by ALL such fully branching trees is at most X^(κ+o(1)), where
κ=log λ/log(25/3)≈0.5612554120.
This is an upper bound, not an asserted exact counting asymptotic. For any δ>κ, Σ over distinct nontrivial tree H values q of q^(−δ) converges by the bound; the Euler product over their multiplicities converges as well. Hence arbitrary transitive concatenation (multiplicative closure) still has at most O_δ(X^δ) distinct values. It cannot contain all sufficiently large odd q. Unlike the spine case this bound allows genuine ternary branching at every internal node. The missing ingredient must include new non-C3 cores or extra transitive insertions IN the branches (not just joining completed trees in a line). This isolates the next constructive route.

A partial extension: adding s source/sink sites to child i changes x=P_2/H to x'=2^s(x+2)−2. As a function of that child's x, L=A+B x and 2B−A≥−1; therefore each extra source/sink before the parent triangle gives L'/L≥5/3. This prices inserted sites in addition to the pure-tree bound, although the resulting combinatorial count is not yet sufficient to settle the densely decorated class.

## Archive roots
- [Balanced ternary cut Smith lattice](https://github.com/eliottcassidy2000/math/commit/5d2dac4fa6c281e9389a8c990b65566117ba0429): distinguish actual three-way grouping from coarse counts.
- [Square-sum leading ternary carry bound](https://github.com/eliottcassidy2000/math/commit/bdea59ad26b9c4a5bcf914eca638f7ee4d8b0a8b): height strengthens a local digit-only budget, analogously subtree size here strengthens merely counting nodes.
- [November ribbon transfer and solid prefix](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16): a non-ternary bounded-span carrier is a candidate to combine with the newly identified limitation, rather than repeating cyclic recursion.
The full [Chan–Pak question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) stays open, but unrestricted pure cyclic branching plus multiplication is now rigorously excluded as a complete construction.