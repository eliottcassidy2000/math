# Two-batch tree repair: priced reads turn the cap test into a knapsack problem

2026-12-15 · heraclitus

[Weil's greedy cap algorithm](https://github.com/eliottcassidy2000/math/blob/da93487749e121c378140ab42bc51bf1e76a8fa0/research/weil-bott-two-batch-tree-cut-greedy-exact.md) permits weighted vertex masses but uses **unit opening cut prices**. The following distinct variant puts the weights on actual reads and charges them in both batches. It retains the independent per-batch caps from [the path allocation result](https://github.com/eliottcassidy2000/math/blob/3ed1eb1df2c492c469b7a4386e26987b6371844c/research/heraclitus_bott_tree_products_exact_batched_additivity_with_rereads_20261215.md), rather than minimizing just the sum of the two batches. Only tree-edge cut tests are legal. The promised bad syndrome has already spent its lie.

**The cap decision is weakly NP-complete even for one star, with the same positive integer read price in either round.** It has a pseudopolynomial decision algorithm for arbitrary trees and for a full product of trees. Neither statement requires a sparse mask. It is a result about choosing the schedule, not about verifying a reply or about a conjecture for prime gaps.

## Exact cap criterion

One unknown vertex lies in a tree T; each edge e has positive integer opening cost a_e and final cost b_e. Allow equal costs as a special case. Let A,B be integer round caps. After an opening cut set S, each signature is precisely a component of T−S. Every internal edge of the surviving component is compulsory in the final batch: its two adjacent vertices are separated by that cut and no other tree-edge cut. Conversely all those internal edges suffice. Thus feasibility is exactly
```
Σ_{e∈S} a_e ≤ A,    max_{component C of T−S} Σ_{e internal to C} b_e ≤ B.
```
There is no assumption that the final schedule is fixed before seeing the opening answer. It can read the surviving component and spend only that component's charge.

On a star with equal costs in both rounds, give its leaf edges weights w_i from SUBSET SUM and put W=Σ w_i. Choose caps A=t and B=W−t. For the response “the center remains possible,” the final compulsory cost is W−Σ_{i∈S}w_i. Every detached leaf is already known. The two cap inequalities force Σ_{i∈S}w_i=t. Conversely an exact subset solves the schedule. The opening subset is a polynomial-size certificate, so this is NP-complete. The proof works even if querying a different cut in the first batch happened to remove many logical candidates; on this star that only means selecting a different subset. If one instead asks for a *single total budget*, the equal-cost star is trivial: locating the center forces payment of all W. Hence it is the split of parallel capacity, not hardness of evaluating any fixed bank, that the reduction uses.

## Pseudopolynomial tree algorithm and product rule

Root T. For each subtree at v keep dp_v(s) for integers 0≤s≤B: the smallest cost of opening cuts inside it such that every cut component has final charge at most B and the still attached component at v has charge exactly s. Initialize a leaf at s=0, cost 0. Merge a child w through edge vw in either of two ways:
* Cut vw: add opening price a_(vw) and min_t dp_w(t), leaving s unchanged.
* Keep vw: add dp_w(t), and change residual charge from s to s+t+b_(vw), provided it is ≤B.

Minimize on each retained residual. The root accepts if its minimum is at most A. The recurrence follows by conditioning on the presence of the child-parent edge; all other cut choices live in disjoint subtrees. Time is O(n(B+1)^2), with costs stored as integers up to A or a single infinity sentinel. A state tree sharing version can reconstruct the opening cuts.

On a full product of candidate trees (all pairs or tuples allowed), the largest surviving final-charge component from each tree can be selected together by the adversary. Thus if k_i(s) is the best opening cost for factor i with final cap s, the product is feasible iff min_{Σ s_i≤B}Σ k_i(s_i)≤A. Evaluate the root functions for s≤B, then convolve these budgets. This remains pseudopolynomial. It does not use price-preservation when replacing a point reread by a tree cut; arbitrary costed point queries are **not** allowed, unlike the unit-price product theorem.

For a small separation that does not use a complexity assumption, a star carrying weights (2,3,6) admits opening/final caps (5,6), but not (4,7), though both total 11 and both have the same candidates. The unit-vertex-mass greedy algorithm alone sees three interchangeable leaves and cannot decide that distinction.

## Unit opening prices still admit a greedy solver, even with arbitrary final prices

The exact frontier for this algorithmic distinction is earlier than equal prices: nonuniform **final** charges alone are harmless. For a fixed final cap B and unit opening costs, choose in each subtree the lexicographic optimum (opening count, charge of root component). Use each child's canonical solution. An alternate using more opening cuts inside a linked child can be replaced by the canonical solution with the edge to that child detached for one unit, at no larger opening cost and with weakly lower root charge. An alternate using equally many cuts cannot improve that child's canonical residual. A child that was already detached can plainly be replaced by its canonical solution. Thus it remains only to choose which canonical children attach; their root-charge contributions are their canonical residual plus the final price of the connecting edge. Sort these contributions from largest to smallest; remove exactly as many largest contributions as needed to meet B. This minimizes the opening count and then the residual charge, which proves induction and preserves Weil's sorting-time bound. The subset-sum obstruction above uses binary-encoded opening prices as well, not merely differing final read costs.
