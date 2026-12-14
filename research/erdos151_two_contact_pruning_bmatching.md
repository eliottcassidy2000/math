# Degree-two pruning in the selective shadow is a capacitated matching problem

The [uncapped shadow credit](https://github.com/eliottcassidy2000/math/commit/4e360443d138d8e593fd13697888c14693dab4c2) says that volunteers with three or more link contacts can be discarded when optimizing the scalar score. The [exact capacity ledger](https://github.com/eliottcassidy2000/math/commit/2ae33b055e2bf98f924978115cd5dc6561902189) lets us go one step further: **discarding certain degree-two outsiders can improve the exact bound**, although it never improves that scalar score. For each hypothetical simple-mate count, the best such deletion is computable by ordinary maximum-cardinality capacitated matching.

## Fix the retained isolates first

Fix the active parent set of size M and the eligible outsiders after all compulsory shadow removals and any chosen high-contact pruning. Write u for the number of eligible outsiders, a_i for their individual contact counts at the active parents i, and L=Σa_i. Assume a counterexample has w simple mates and put x=M−w. Each remaining candidate for pruning has exactly two distinct active contacts, so encode these candidates as edges of a multigraph G₂ on the active parents (parallel edges mean distinct outsiders). Removing such vertices **does not change the actual simple-mate count**: no removed vertex is simple, and the active parent set stays fixed. Thus in a proof by contradiction one may optimize the pruning separately for each hypothetical w, even without knowing its value.

For a set D of removed degree-two outsiders, let S_x(D) be the sum of the x largest entries of (a_i−deg_D(i)). After pruning the support lower bound is
```
3u−L−2w − [ |D| + min(S_x(D), floor((S_x(D)+wx)/2)) ] .
```
Indeed each removal lowers u by one and L by two. The second branch of this minimum cannot improve under such pruning: deleting p outsiders decreases S_x by at most 2p, so p+floor((S_x(D)+wx)/2) is at least the original half-branch. All improvement is in minimizing |D|+S_x(D).

## Solve it exactly

For any vector of nonnegative integer loads A_i the sum of its x largest entries is
```
min over integer λ≥0 of [xλ+Σ_i (A_i−λ)_+] .
```
A minimizing λ is any integer between the x-th and the next largest load, with the evident endpoint conventions for x=0 or M. For fixed λ put b_i=(a_i−λ)_+ and let ν_b(G₂) be the largest number of edges in a subgraph with degrees ≤b_i. Then
```
min_D [ |D| + S_x(D) ]
  = min_(0≤λ≤d_U) [ xλ + Σ_i b_i − ν_b(G₂) ],
```
where d_U=max_i a_i. To prove the fixed-λ minimization, subtract Σ b_i. The quantity to maximize is Σ_i min(b_i,deg_D(i))−|D|. Whenever a vertex is over capacity, delete any one incident chosen edge. Its own truncated term does not drop, the other term drops by at most one, and the edge charge drops by one. Repeat until D is a b-matching. There the objective is exactly |D|, so maximum cardinality is optimal. This gives a polynomial algorithm in the usual b-matching model; if G₂ is bipartite, a capacitated integral flow suffices.

Combine this minimum with the untouched half-branch and compare the resulting support lower bound with the allowed triangle-free K₂,₃-free ceiling. A different optimal D may be used for each w: every hypothetical counterexample would possess exactly one w and has to survive its own pruning test. This proves a sharper sufficient certificate, not a claim that every marked host passes it.

## Small illustration

For six active parents, w=4, and raw loads (4,4,1,1,1,1), the nonsimple contact budget is S₂=8=wx. If one eligible degree-two outsider joins the two highest-load sites, discarding it changes the top sum to 6 and pays one pruning unit. The exact support lower bound increases by one, while the scalar three-contact-cut score strictly decreases. This is a local load example rather than a purported counterexample graph. The optimization uses the actual contact pair, not two independent marginal degrees.

Archive transfers: the [full shadow cut](https://github.com/eliottcassidy2000/math/commit/4e360443d138d8e593fd13697888c14693dab4c2) prices removed contacts; [the wedge forest circulation test](https://github.com/eliottcassidy2000/math/commit/458366f32035ca5f33527e1466494832e23bad8c) retains paired incidences to avoid fictitious independent budgets; the [two-contact shadow cancellation](https://github.com/eliottcassidy2000/math/commit/cef6cffb50a4f3ac7437cbb21baec951e6d92cb0) distinguishes a support counted once from a contact counted twice.
