# The optimal Project 04 precision schedule is the size of the prefix trie

[Hardy’s exact recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3f42aae6ed38395cb297ab696f8258b3ab40d6fc/notes/project04-disjoint-slope-cylinders-sharp-precision-schedule.md) prices any prescribed test order for disjoint slope cylinders in one affine chart of a DVR. For centers t_i, depths d_i and common-prefix lengths ℓ_ij, it is
```
k_j = max(d_j, max_{i<j}(k_i + d_j − ℓ_ij)).
```
This recurrence **always reduces to its adjacent predecessor**. The minimum possible final precision over orders equals the number of edges in the rooted prefix trie of the demanded cylinders. A depth-first leaf order attains it. This is separate from the [optimal number of stored numerical reads](https://github.com/eliottcassidy2000/math/blob/40bb0a93a4a3b22c39a113ba3b34d355653bc529/research/project04_rank_two_exact_fixed_menu_cylinder_antichain.md).

## Why only the last predecessor matters

For i<j−1 the earlier inequalities give k_(j−1)≥k_i+d_(j−1)−ℓ_(i,j−1). The ultrametric property gives ℓ_ij≥min(ℓ_(i,j−1),ℓ_(j−1,j)). The two overlaps with j−1 are both strictly below d_(j−1), since the cylinders are disjoint. Therefore
```
k_(j−1)−ℓ_(j−1,j) ≥ k_i−ℓ_ij.
```
Moreover k_(j−1)≥d_(j−1)>ℓ_(j−1,j), so the initial d_j clause is also dominated. This yields the exact closed form k_n=Σ d_i−Σ_{j>1}ℓ_(j−1,j).

## Optimal order

In the prefix trie the leaves are the prescribed cylinder addresses (words of lengths d_i). If a nonroot prefix vertex has n_v descendant leaves, its edge contributes n_v to Σd_i. Its contribution to Σℓ_(j−1,j) is the number of consecutive pairs both lying in its descendant set, at most n_v−1. Thus each edge contributes at least one to the precision. Any depth-first order makes every descendant set a consecutive interval, attaining n_v−1 simultaneously. In fact an order is optimal iff every prefix subtree occurs in one consecutive block. One can read off the optimum by counting distinct nonempty prefixes, with no sorting optimization or max-by-all-predecessors search.

## Realize exactly that antichain across all precision/degree tests

Use coordinate basis rows in degrees 0 and 1, then add the Hardy rows in chosen order at successive degrees. The j-th row is π^(k_j−d_j)(b−t_j a). These leading valuations strictly increase because k_(j+1)−d_(j+1)=(k_j−d_j)+(d_j−ℓ_(j,j+1)). For any nonfinal designated degree cutoff, the next row gives a 2×2 minor of valuation (k_j−d_j)+k_j: its residue slope differs from t_j at exactly ℓ_(j,j+1). All high rows vanish on the designated cylinder at precision k_j, so the second Smith exponent is at least k_j, and this minor proves equality. Thus each designated cylinder is the tightest requirement of its degree cutoff, over **all** precisions, not just the named tests. At the final cutoff add a second marked monomial of the *same total degree* with coefficient π^k_n a (two variables suffice). This companion is zero at precision k_n, ensures the second Smith exponent is exactly k_n, and adds no intermediate degree cutoff. Without the companion the final condition tightens to an exact line at unbounded precision; the same numerical menu still works.

This is a local coefficient-register theorem, not a Lean rebuild. The trie path is a laminar bookkeeping structure, not a statement about the shape of a global shtuka. Related archive ingredients include the [higher Smith pivot clock](https://github.com/eliottcassidy2000/math/commit/f42517e14e2eb2fadfde298bc4d5c2ebe6d0f33d), [homogeneous Smith degrees](https://github.com/eliottcassidy2000/abstract-structures/commit/d9753c1a36cc4c140d3de92a4d18994f4a42af70), and the distinct [Zeckendorf–Ferrers carry atlas](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), where mounting one physical mark can likewise constrain a hierarchy of shorter addresses.
