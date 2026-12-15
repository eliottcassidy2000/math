# Optimal precision for disjoint coefficient-read cylinders is the size of their prefix tree

**Local rank-two coefficient theorem.** Start from the [sharp schedule for a prescribed order](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3f42aae6ed38395cb297ab696f8258b3ab40d6fc/notes/project04-disjoint-slope-cylinders-sharp-precision-schedule.md). Let C_i be disjoint finite projective cylinders in an affine chart of a DVR, with depth d_i and pairwise common prefix ℓ_ij. A test at its chosen degree and precision must give exactly C_i as the set of primitive low-degree reads. Let T be the rooted residue trie of the cylinder words, including any common stem.

**The exact smallest maximum test precision, allowing the order of the tests to vary, is the number of edges of T.** An order is optimal precisely when every subtree's cylinder leaves occur as one contiguous block. A depth-first order attains it. The exact excess of any order is the sum, over trie edges, of the number of times the order reenters the descendant subtree after leaving it.

## The schedule is a path, not a dense recurrence

Put c(i,j)=d_j−ℓ_ij. The original schedule has k_j=max(d_j, max_(i<j)(k_i+c(i,j))). For three distinct leaves i,j,k, the prefix inequality ℓ_ik≥min(ℓ_ij,ℓ_jk) and both ℓ_ij,ℓ_jk<d_j give
```
c(i,k) ≤ c(i,j)+c(j,k).
```
Thus inserting an intermediate visit can only increase the path cost. Likewise the chain from the first leaf costs at least a direct start at any later leaf: d_i+c(i,j)≥d_j. By induction the maximum at each stage comes from the full consecutive chain. Its last value is exactly
```
Σ_i d_i − Σ_i ℓ_(i,i+1).
```
On each edge e of the trie, the first sum counts the number of leaves below it. The second counts the neighboring pairs in the order both below it. Their difference is precisely the number b_e of contiguous blocks of such leaves. Hence the excess above the edge count is Σ_e(b_e−1), and zero is equivalent to the stated contiguity property. This argument is unaffected by unequal depths.

## How many different lifts can be forced on one residue direction?

If the residue field has size q, the best achievable largest test precision for **some** collection of m pairwise disjoint finite cylinders all in one residue direction is
```
m + ceil((m−1)/(q−1)).
```
Below the one-edge stem, a trie with m leaves and I internal vertices has m+I−1 internal-chart edges. Since every node has at most q children, (q−1)I≥m−1. A rooted q-ary tree with exactly ceil((m−1)/(q−1)) internal vertices is obtained by expanding one leaf at a time into up to q children, using the final expansion to make up the remaining leaf count. The one root stem restores the displayed count, and any such tree is realizable by residue digits. Conversely tree depth alone cannot substitute for this budget: distinct leaves charge distinct edges even though all start in the same residue direction.

This optimizes a finite family of prescribed cylinder tests, not the cost of checking every intervening precision in a compressed description. The [all-precision menu theorem](https://github.com/eliottcassidy2000/math/blob/23c00bac2f3aeeb3abe955cec63fe9bd6ce929cc/research/project04_rank_two_all_precision_exact_menu_antichain_20261215.md) addresses that separate question; in the univariate case its exact leading kernel point is not a finite-depth leaf. Neither result identifies a Lean pivot or a global arithmetic section.
