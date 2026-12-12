# Exact exponential-risk search on irregular marked trees

The [weighted mean theorem](https://github.com/eliottcassidy2000/math/blob/f50c569e36619ac35ec7196e1662dc4b63001e3e/05-knowledge/results/gauss_irregular_marked_valuation_tree_weighted_mean_20261212.md) and the [uniform Haar risk comparison](https://github.com/eliottcassidy2000/math/blob/a9d8fdac387ca3a5a65cf42d12358f70f7d3e783/05-knowledge/results/shannon_valuation_risk_sensitive_probe_law_20261212.md) extend to an exact O(b log b) merge at a node of arity b for every fixed z≠1. Maximize the weighted sum of z^reads for 0<z<1, or minimize it for z>1. Repeated output labels and arbitrary positive leaf priors are allowed, and probes are unit cost.

For a mixed child i, let F_i be its optimal weighted exponential moment, including its first local probe. The query that first hits it is already that local probe, so no extra membership factor is used. A searched pure child has instead F_i=z w_i, where w_i is its total weight. If a tail T of pure children of one label is left unqueried, and searched children are i_0,…,i_(s−1), the exact root objective is
```
                Σ_(j=0)^(s−1) z^j F_(i_j) + z^s Σ_(i∈T) w_i.
```
As in the mean proof, before the first hit the all-misses path just gives an ordered list of searched children. A stopped tail must be pure with common label, and after a hit earlier sibling misses conveyed no information within that child. The positive factor z^j permits the child to optimize the same risk.

**Sort by effective weight, not physical mass.** Adjacent swap shows that decreasing F_i is optimal for both objectives: the difference between i,j and j,i is (1−z)(F_i−F_j), whose sign favors i first in either the maximizing z<1 or minimizing z>1 problem.

**Still test only the lightest same-label tails.** For a fixed tail size and label, suppose it contains a heavier pure child of weight w′ while a searched pure child of its label of weight w<w′ occurs at position j. Put the heavier one in that same position and leave the lighter one in the tail. Before re-sorting, the change is (z^(j+1)−z^s)(w′−w), favorable in either risk direction because j+1≤s. Re-sorting improves it further. Therefore each color only contributes the prefixes of its increasing weight list.

**Evaluate all tails at one sorting cost.** Sort the full searched children once by decreasing F_i. Store the active sequence in a segment tree whose concatenation law is
```
 (n,S) ⊕ (m,U)=(n+m,S+z^n U).
```
Each deletion returns the new searched sum and length in O(log b), and the unsearched tail mass updates in constant time. For each color remove its lightest children successively, test every prefix against the full search, and restore them before changing colors. There are O(b) deletions and restorations over all colors. This proves the exact merge bound and constructs the policy. At a pure node stop, so its unsearched moment is its full weight; its searched contribution at a mixed parent remains z times that weight.

The ordering really can differ between risk choices: a dense but difficult child can have smaller F_i than a lighter fast child when z<1 and larger F_i when z>1. No universal convex-loss order for all weighted irregular trees is asserted.
