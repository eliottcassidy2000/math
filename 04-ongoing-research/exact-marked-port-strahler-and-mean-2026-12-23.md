# Exact port-reading recurrence: from ternary trees to adaptive marked lifts

Given a known rooted tree and a nonempty set of candidate vertices at one common depth, identify the hidden candidate by querying its exact integer distance to any chosen vertex of the tree. This is an idealized marked Gram/port model, not a reconstruction of an unknown tree.

## Reduction to an enriched trie

At fixed candidate depth H, the answer to a probe q is equivalent to depth LCA(q,x) because d(q,x)=depth(q)+H−2 depth LCA(q,x). A probe at a candidate leaf below q determines the answer at q by truncation. If q has no candidate descendant, let u be the deepest ancestor of q with a candidate descendant; LCA(q,x)=LCA(u,x), so a probe at any candidate descendant of u dominates q. Consequently candidates themselves suffice as probes; extra vertices or unequal positive edge lengths (still assuming common candidate distance from root) do not improve the optimal budget. Prune empty branches and suppress unary branches. The remaining hierarchy is a rooted trie.

## Exact deterministic worst case

Set C(single candidate)=0. At a branching node with k children, let their budgets be c_1≥…≥c_k after sorting. Then
C = max_{j=1,…,k}(c_j+j−1).
This includes the star value k−1 and a one-child node can simply inherit its child budget.

Proof: a probe in a child either returns the same root LCA for every other child or enters that child and produces its first internal answer. On the sequence of outside answers the policy chooses an order of child exclusions. Repeated queries outside the remaining children convey no new information and can be discarded. After j−1 exclusions, if the true candidate lies in child j, the strategy must pay at least c_j further queries; if it is a tested singleton it must also pay one query, while the last singleton is inferred without a query. Conversely use an optimal first probe/strategy in each child in that order, and move on only upon the common outside answer. The optimal worst cost for any order is therefore max_j(c_j+j−1), since tested singleton's additional cost is bounded by k−1 from the last position. Swapping adjacent out-of-order budgets cannot increase this maximum, proving the formula.

For k=2 the recurrence is exactly the Horton-Strahler recursion with leaf value 0: unequal child values return their maximum; equal values increment it. A binary comb with arbitrarily many candidates therefore needs just ONE integer distance probe: it decodes the entire shared-prefix length. A full binary tree of height h requires exactly h. For a complete b-ary tree height h it gives (b−1)h, matching the explicit adversary. This replaces a degree/size bound by the precise recursive seam rank.

If candidates may have different depths, one root query reveals their depth; applying the fixed-depth recursion to that slice is optimal up to one query. At least max_H C_H is necessary, by restricting the candidate promise to each slice.

## Exact mean with a known prior

Each nonempty child has conditional probability p_i and optimal conditional expected internal cost E_i. For a fixed testing order, the exact average is
Σ_j p_j[(j−1)+E_j+1_{child j is singleton and j<k}].
The last child is inferred after all other children are excluded; if nontrivial, it still requires its optimal internal search. On entry to a tested nonsingleton, its first query also already acts as the membership test. The same outside-transcript argument proves the lower bound on each conditional expected cost. For any fixed last child, the optimal previous order is decreasing probability (adjacent exchange); minimize over the choice of last child. This is a finite deterministic strategy, not an independence approximation. For a uniform full b-ary tree of height h≥1,
E_h=h(b−1)/2+(b−1)/b.
Indeed at the bottom k=b singleton tests give that formula for h=1; above the bottom all children are nonsingletons and contribute the same expected cost plus (b−1)/2.

## Cross-register uses

* The ternary pythagorean descent tree and guarded Zeckendorf addresses naturally have common-depth hypotheses, while the 1/8 multiplication wedge's actual integer height would require separately reading the depth. The bound shows why depth and branching uncertainty must not be charged twice.
* The old binary Rule-90/Pascal mark distinguishes a common prefix from an unresolved branch; exact distances give that prefix at once, analogous to one physical carry register rather than separate bit tests.
* The integral one-bit-lift Gram gives a weighted block-tree distance. If ports lie on a common-distance shell in that incidence tree, weighted depths simply replace ordinary depths in the same recursion (probes at word ports suffice, as descendants dominate interior probes). Exact Smith factors alone, which lose the binary tree shape, cannot supply this rank. This is a constructive decoder from named distances, not a theorem for arbitrary tournament isomorphism.

Independent replay: 350 randomly generated rooted trees with 2–10 leaves and branching arities 2–5. The comparison algorithm optimized over every candidate subset and every possible leaf probe using LCA answer partitions. Both deterministic minimax and uniform-prior expected complexity matched the recursive formula for every tree. (Unequal actual leaf depths were conceptually padded to a common depth.) No assertion of Collatz termination or prime adjacency follows.
