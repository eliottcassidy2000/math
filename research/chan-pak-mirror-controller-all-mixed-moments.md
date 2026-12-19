# Owner-cycle law for all joint moments of mirror half-orders

For fixed mirror controller C, let X_π be the literal number of representative assignments contributing to a proposed half-order π. Marks are independent fair signs. Extending [Euler's two-order test](https://github.com/eliottcassidy2000/math/blob/21951bb666103c13ddc9ddf654273081b332c9ac/research/euler-mirror-controller-exact-covariance.md), the exact joint moment for any list π₁,…,π_q is an XOR consistency test on a named bipartite graph at each owner:
```
E[∏_r X_(π_r)] = 0                               if any owner cycle is negative,
                 2^(sum of owner cycle ranks)   otherwise.
```
For two actual half-orders the negative case is impossible, so their covariance is always nonnegative. It can fail at three orders even when every pair has zero covariance.

## Signed bipartite graphs

For each controller i make a graph whose left vertices are all q order indices, including isolated ones, and whose right vertices are the marks owned by i used at least once in the list. Join order r to a used mark e when π_r tests it, with sign + if the step follows its controller direction and − otherwise; a seam test has sign +. Denote the edge, vertex and component counts by E_i,V_i,c_i, and set b_i=E_i−V_i+c_i.

A joint assignment solves x_(r,i) m_e=ε_(r,e) at each graph edge. A negative cycle makes this impossible. If every cycle is positive, one freely chosen sign per connected component gives all solutions: propagate along a spanning tree, and positive cycles ensure the remaining edges agree. Thus controller i contributes 2^(c_i−M_i), where M_i is the number of right vertices and the denominator is from averaging the independent marks. Summing exponents over all owners gives ∑ b_i: there are nq left vertices and exactly nq tests, including the seams. This also handles repeated orders, isolated owners and arbitrary higher moments.

## The first genuinely joint obstruction is a hexagon

With q=2, every possible owner cycle is a four-cycle: two commonly tested marks at one owner. If both are ordinary, the owner must be between its two neighbors in both orders; reversing the local triple flips both direction signs together. If one is a seam, both orders have the same ordered last two pairs. Hence the cycle is always positive. In particular Cov(X_π,X_ρ)=2^b−1, an exact nonnegative number. A shared mark without a second test at its owner does not move it.

With three orders the first counterexample has four physical pairs a,b,c,i. Let i beat each of a,b,c in the controller, and take
```
a i b c,     b i c a,     c i a b.
```
The three comparisons at the outer pairs and the three seams are all different across the orders. Each pair of orders shares only one i-mark, and has joint moment 1 (zero covariance). The three together form a six-cycle at i: each i-mark is used once forward and once backward, so the product of edge signs around that cycle is −1. Their joint moment is 0, and their third mixed cumulant is −1. The four-pair example is minimal for an obstruction using only ordinary marks: the six-cycle needs three different marks at one owner, and three different ordinary marks require three other pairs.

Thus all second moments can agree with independence on a given triple while a higher joint moment detects an exact contradiction. This is a signed cycle test for the marked fold, not a lower bound on the full Chan–Pak spectrum.
