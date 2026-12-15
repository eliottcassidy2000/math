# Old cross-edge rereads never help rectangular tree search, at any batch limit

Continue the [tree-syndrome localization](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md), the [exact 3×8 intermediate budget](https://github.com/eliottcassidy2000/math/blob/0af6b6931f5dad0aeda33266ee79c492f2767413/research/bott-mixing-forest-three-eight-exact-two-repair-batches.md), and [the independent square-family signature bound](https://github.com/eliottcassidy2000/math/blob/73a6f2b8a508d7eef8999ba10c4331c19e2eccc5/research/bott-cross-syndrome-bounded-feedback-path-products_20261215.md). After the lie has been spent, suppose every pair of endpoints in the two named trees is possible. A fresh tree probe is a cut along an edge, while rereading an old cross edge asks whether the endpoint pair is one specified point. Costs are worst-case total reads with at most R batches and arbitrary feedback between them.

**Theorem.** Point probes never lower the optimum. For any two trees and any positive batch count, the exact product budget is the sum of the individual R-batch cut-search budgets. In particular, for paths of a and b vertices it is C_R(a)+C_R(b) for *every* a,b,R, not just equal perfect powers, where C_R(n) is the least sum of (s_i−1) over R positive integer arities whose product is at least n.

## Moving points past a batch

Write F_R(S) for the unrestricted cost on a candidate set S judged with these probes; the following inequality is also valid on nonrectangular sets. If P is a subset of S and R≥1, then
```
F_R(S) ≤ |P| + F_R(S without P).
```
Add a point test for each member of P to the first batch of an optimal strategy for S without P. If one hits, stop; if all miss, use the bundled first batch and the remaining strategy. If S without P is empty, simply ask about all but one point in S. These are honest probes; if a fault were still available, a hit would not have this meaning.

Now start with a full rectangle and consider an optimal first batch with i+j tree cuts and p point probes. Discard duplicate queries. The cuts alone partition the rectangle into products C of connected subtrees. For each child C the original algorithm after negative point replies has R−1 batches to distinguish C without P_C, where P_C is the subset of tested points in C. When R≥2, the inequality shows how to distinguish **all of C** in R−1 batches at cost at most |P_C| plus its original negative-branch cost. If all of C was queried by points, just ask about all but one of its points; no negative branch is needed. Since |P_C|≤p, dropping the point probes from the initial batch and restoring them locally can only reduce the worst cost. The new first batch is cut-only and every child is rectangular again, so induction applies.

At R=1 the only cut signatures are the rectangles from i distinct cuts in the first tree and j in the other. There are (i+1)(j+1) rectangles, and to distinguish all a b pairs one must point-test every pair but at most one per rectangle. The cost is at least i+j+ab−(i+1)(j+1)≥a+b−2: putting A=a−i−1 and B=b−j−1, the difference is A(b−1)+Bi ≥0. Reading all tree edges meets the bound with no point tests. This handles the terminal batch in the induction.

## Exact sum, not just a joint information bound

After a cut-only first batch, every pair of cut components can occur. By induction the maximum continuation cost is the sum of the maximum single-tree continuation costs, since each of their worst components can occur together. Minimizing the first batch then factors into separate single-tree minimizations. This proves the sum and describes an optimal procedure. For a path, the cheapest worst component after s−1 cuts has ceil(n/s) vertices; iterating gives exactly C_R. Balanced arities maximize the product at a given total cost.

The full rectangle assumption matters. For a host with missing cross edges, or with an extra observation coupling the endpoints before repair, the base case need not price a rectangle. This is a result about the named honest repair queries, not a statement that arbitrary first panels or adaptive sparse-host decoders ignore old reads.
