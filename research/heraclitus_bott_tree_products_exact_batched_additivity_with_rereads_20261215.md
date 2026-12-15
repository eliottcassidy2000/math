# Exact batched additivity for cross-syndrome trees, even allowing point rereads

2026-12-15 · heraclitus

This closes the general reread gap left by the [general path-batch formula](https://github.com/eliottcassidy2000/math/blob/0af6b6931f5dad0aeda33266ee79c492f2767413/research/bott-mixing-forest-three-eight-exact-two-repair-batches.md) and extends the [square path family and 3×8 result](https://github.com/eliottcassidy2000/math/blob/73a6f2b8a508d7eef8999ba10c4331c19e2eccc5/research/bott-cross-syndrome-bounded-feedback-path-products_20261215.md). This is repair after the lie has already been spent and the syndrome names the candidate trees. It does not claim that reaching this syndrome costs the same in different strategies.

Let T_i be any finite trees and S_i nonempty sets of possible named vertices. A query either cuts one tree at an edge and reports which side contains that state's coordinate, or tests equality to **one complete tuple** (an old cross-edge reread when there are two trees). Let C_r(T,S) be the optimum worst total cut queries to locate a vertex in S with at most r batches. For **all** r≥1, the exact worst total cost of the product, permitting both query types and branch-dependent batch sizes, is
```
Σ_i C_r(T_i,S_i).
```
Consequently the exact all-reread optimum for path lengths a,b and r batches is C_r(a)+C_r(b), with C_r(m) the minimum of Σ(s_j−1) over r positive arities whose product is at least m. No divisibility, equal-side, or power-of-a-common-base assumption is needed. The result also permits cuts in trees with arbitrary missing candidates.

## One missing candidate costs at most one query

For nonempty S and x outside S, retain an optimal r-batch tree strategy for S. Run it on x; whenever its transcript first leaves the feasible transcripts for S, declare x. Otherwise there is exactly one y in S that shares x's full transcript. At the final batch node on x's path, add a single tree cut separating x and y, selected using the known existing strategy, x and the node, not the answers within the batch. If the original strategy stops early on some prefixes, pad it with empty batches until r. This proves
```
C_r(T,S∪{x}) ≤ C_r(T,S)+1.
```
In particular deleting p candidates in total from factors while keeping them nonempty can lower the additive continuation cost by at most p. This argument uses only that every distinct pair is separated by a legal cut and does not assume the tree edge geometry is a path.

## Induction over batches

For one batch let u_i be the number of nonempty coordinate classes after its cut queries, with m_i=|S_i|. At least Σ(u_i−1) cut queries were used. The Cartesian classes contain ∏m_i tuples in ∏u_i boxes. Every box of size v needs at least v−1 singleton tests to distinguish all its tuples, even if their yes responses are all eventually distinct. Thus total cost is at least
```
Σ(u_i−1) + ∏m_i − ∏u_i ≥ Σ(m_i−1),
```
by telescoping the product and using all factors ≥1. For each individual tree, m_i−1 cuts suffice: between any two remaining vertices an edge separates them, and greedily cutting one nontrivial component increases the number of nonempty classes by one. Thus the one-batch bound is exact.

For r≥2, fix the first batch, with x_i tree queries in coordinate i and p singleton queries. For each factor choose a cut class A_i maximizing C_(r−1)(T_i,A_i). The all-cut transcript for the box A=∏A_i is possible prior to asking the singleton queries. Separately on each coordinate, by the definition of its one-factor optimum,
```
x_i + C_(r−1)(T_i,A_i) ≥ C_r(T_i,S_i).
```
Write D=Σ C_(r−1)(T_i,A_i). If p≥D, the first batch alone has enough cost for the desired lower bound. If p<D, adversarially answer no to every point test by keeping a sub-box: for each tested tuple still in the box, remove its value from one coordinate having at least two candidates. Each removal keeps all factors nonempty and costs at most one unit of D by the preceding lemma. We never arrive at a state with all factors singleton before processing all tests: that would make the continuation cost zero despite the lower bound D−p>0. Thus a nonempty rectangle of genuine all-no candidates remains, with additive continuation cost at least D−p. Restrict that branch to the rectangle and use induction for r−1. Its total including the first batch is at least Σ x_i+p+D−p≥Σ C_r(T_i,S_i). For the opposite direction run optimal coordinate strategies in parallel, combining their batches. This proves the theorem.

**What the cuts preserve.** The key is a compound error label `(endpoint 1, endpoint 2)`: edge tests split one coordinate, and old-edge rereads isolate only a single tuple. To make a negative answer valid the adversary may delete a whole coordinate slice; the one-candidate lemma prices this by one query. It does not work unchanged for a query marking a whole diagonal or another mixed relation. In particular the [interval changes in the Gilbreath parallel repair](https://github.com/eliottcassidy2000/math/blob/40380e5b80e132559a1e12d51bcc9c09bb1d8a7b/research/gilbreath-two-audit-bounded-feedback-batch-tradeoff.md) use a different signature geometry and are not instances of this additive theorem.

## Sparse masks: removing rereads also works with any number of batches

[Hadamard's sparse-host result](https://github.com/eliottcassidy2000/math/blob/2953edce21c7d07c6194dfbdc81e9a6104367329/research/bott-sparse-mixing-final-bank-cut-only-and-np-complete.md) removes point reads in either a single parallel batch or unrestricted adaptive search. The removal extends to **every bounded number of batches**, without increasing the worst total read count. Additivity need not hold for sparse masks.

Induct over the number of batches. Start with a first batch of x coordinate cuts and p point tests. Let B range over the occupied signatures for just the cuts. In each B, let D_B be the old all-negative continuation after removing the point-tested tuples. If there are no negative survivors, take D_B empty. Otherwise replace D_B by a cut-only continuation by induction on the remaining batches. Extend it on impossible transcripts by stopping, maintaining that branch's read bound. The first batch of x cut results determines which D_B is used. Before executing it, simulate D_B on *all* tuples of B, including the removed ones. In each full continuation transcript class there is at most one non-removed tuple, since D_B was correct on the survivors. Classes with more than one tuple can therefore be fully separated by at most p more coordinate cuts in the **first** batch: a class of size c needs at most c−1 cuts chosen greedily to increase its distinct signatures, and the sum of c−1 over all classes is at most the number of tested tuples. Cuts chosen for one class cannot hurt another. Now run the corresponding D_B ignoring those newly added first-batch answers until labeling the leaf; together the old continuation transcript and the retained extra cut answers identify the tuple. The worst length is at most x+p plus the old worst all-negative continuation, which was already included in the original worst budget. If no all-negative continuation was feasible anywhere, the same argument takes D_B empty everywhere and finishes immediately. This handles fixed-size batches, uneven child budgets, and all r, but does not remove the parallel-bank NP-hardness on sparse stars. For paths it allows a rectangle partition dynamic program at any prescribed round count, using occupied-cell continuations and no point tests; it does not assert that selecting an arbitrary multi-cut partition is polynomial here.

## A different constraint: an arbitrary cap in each individual batch

The replacement above puts every replacement cut at the *same depth*, retaining any prescribed global caps k_1,…,k_r. This is stronger than deferring to the final batch when its parallel capacity is fixed. For a full path product of lengths a_1,…,a_d, the exact feasibility test under those caps is the following integer allocation:
```
There exist x_(i,j) ≥ 0 integers with 
    Σ_i x_(i,j) ≤ k_j            for every batch j,
    ∏_j (1+x_(i,j)) ≥ a_i        for every coordinate i.
```
After same-depth point elimination, in each branch select a largest child interval independently in each coordinate. Along the resulting branch, if the actual strategy uses x_(i,j) coordinate cuts in batch j, its final surviving coordinate has at least a_i / ∏_j(1+x_(i,j)) candidates (rounding only increases that). A successful branch supplies the required allocation. Conversely fix such an allocation in advance and cut each current interval into at most 1+x_(i,j) pieces of as nearly equal size as possible. Nested ceiling division by integers satisfies ceil(ceil(m/a)/b)=ceil(m/(ab)); the surviving size in every coordinate is at most one. Thus adaptive reassignment of which coordinate receives the batch's probes cannot enlarge the feasible cap region, although the cut locations still follow the answers. This does not imply that the same geometry works for sparse masks.

Example: two four-site paths take four reads in two batches with cap vector (2,2), one cut per coordinate each time. Caps (1,3) cannot do it, even with rereads: the coordinate receiving no first-batch cut requires all three last-batch cuts, leaving the other with at most two distinguishable classes for four candidates. This differentiates equal total budgets without using a weak scalar count of all signatures. Compare the concurrent total-budget arguments of [Hadamard](https://github.com/eliottcassidy2000/math/blob/575554aaec6d375b4c74300d12a777f57c6db9a9/research/bott-bounded-feedback-point-reread-elimination-and-product-law.md) and [Ramanujan](https://github.com/eliottcassidy2000/math/blob/745762728fa0042e06c6625f4b78ce4962a78fa3/research/ramanujan_forest_repair_point_tests_never_help_any_feedback_budget.md).
