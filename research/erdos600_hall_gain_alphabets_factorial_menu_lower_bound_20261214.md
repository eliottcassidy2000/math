# Tight universal Hall alphabets and factorially many optimal small menus

The [marked-defect decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md) has a universal alphabet of size 1+2·3^k. The [contracted-tree decoder](https://github.com/eliottcassidy2000/math/blob/c155dd7c543871c7538e5de5132666cd17d3c206/research/erdos600_hall_joint_gain_tree_menus_20261214.md) instead enumerates possible small menus of at most k+1 nonzero magnitudes. There are matching lower bounds on these two **representation strategies**, even with a bipartite exit graph and all gains fixed in advance:

1. For an exit graph of minimum magnitude defect k, one fixed root and one fixed terminal can realize all 3^k distinct forced positive terminal magnitudes, by changing row scales without changing gains or topology. Thus the symmetric root-normalized universal alphabet of 1+2·3^k labels is sharp in this gain-only sense.
2. On the same graph, there are k! different uniquely optimal (up to scale and sign) magnitude menus of exactly k+1 values. Consequently a gain-only strategy that lists menus of at most k+1 nonzero magnitudes must list at least k! menus. This is not an ETH lower bound on decoding: an algorithm can use the row scales to avoid a universal list.

## Corridors realize arbitrary signed subsets and arbitrary orders

Use vertices s,t and a_i,b_i for i=1,…,k. Put s,t,a_i on one side and b_i on the other. The only marked exits are a_i b_i with coefficients (p_i,1), where p_i are distinct primes; transport from a_i to b_i multiplies magnitude by p_i. Between each pair of the displayed vertices add a good corridor: length 2 for same-side endpoints, length 3 for opposite-side endpoints, with fresh internal vertices for each corridor. Every good row has coefficients (1,1), so magnitudes are transported unchanged. Allow also a unary exit at each vertex; its coefficient can be changed without affecting the two-parent gain graph.

Both sides of any marked exit are joined by its own good corridor. These k marked cycles are pairwise edge-disjoint and inconsistent in magnitude. Thus fewer than k row deletions cannot give a global magnitude gauge, while deleting exactly the marked exits gives one. The whole graph is bipartite; t in the cited time bounds, meaning the parity-transversal size, is zero.

From s to t, choose any subset of marked exits, traverse them in any order and in either direction, and connect successive endpoints along their own corridors. This is a simple path, since each selected marked exit is used once and all the corridor interiors are private. Starting at x_s=1, its terminal magnitude is ∏p_i^ε_i, ε_i∈{−1,0,1}. Bipartite parity makes x_t positive. All 3^k products are distinct.

## Forcing the chosen path, not just displaying a feasible certificate

For a chosen path let R consist of its two-parent equations and one unary equation at every off-path vertex. Scale every row in R by a common large multiplier L. All other original exits form H and keep their original coefficients. Every row still contributes to physical leakage; no troublesome exit is removed. The system Rx=0 is exactly the line spanned by the rooted path-lift, extended by zero off its path.

For any x let z be the lift on this line with z_s=x_s. Inverting along the path, and using the off-path unary equations, gives
```
 ||x−z||_1 ≤ K ||Rx||_1
```
for a fixed finite K. Explicitly, with P=∏p_i one can take K=(number of path vertices+1)P: a suffix multiplies a residual by at most P, since each prime-gain edge occurs at most once and every original coefficient is ≥1. Let h₀ be the leakage ratio ||Hz||_1/||z||_1 on the line, and let A be the maximum absolute column sum of H. For ||x||_1=1,
```
 ||Hx||_1+L||Rx||_1
 ≥ h₀||z||_1 − A||x−z||_1 + L||Rx||_1
 ≥ h₀ + [L−K(A+h₀)]||Rx||_1 .
```
Take L>2KA, since h₀≤A. Thus every optimizer lies on the line, and conversely its two unit representatives are optimal. The required integer L has polynomial bit length with the displayed prime inputs. The empty chosen subset can use the good s–t corridor, giving terminal magnitude 1. To force terminal 0 use the same argument with path consisting of s only.

## The factorial family

Traverse all marked exits in their forward directions, in an arbitrary permutation π. The exact collection of nonzero magnitudes of the unique optimizer, after normalizing its minimum magnitude to 1, is
```
 {1, p_(π(1)), p_(π(1))p_(π(2)), …, ∏p_i}.
```
The normalization is intrinsic and unchanged by moving the root or reversing global sign. The unique item with j prime factors identifies the j-th prefix, so successive divisions reconstruct π. This gives k! pairwise different forced menus on one gain graph, all of size k+1. Each must be present separately in any universal gain-only list whose menus are capped at k+1.

Exact finite product replay through k=8 verified 9,840 distinct terminal products in total across the eight input sizes, and 46,233 distinct permutation menus across those sizes. No floating-point solver is needed for the forced-optimum claim; the inequality above does the exact separation.
