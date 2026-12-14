# A path reaches the one-lie sphere bound for every cut-code rank

This closes the one-query gap in the [cycle decoder](https://github.com/eliottcassidy2000/math/commit/175d2e8bc737320ad5eb9795fd0f14439fd1fee6). In the full-support rank-one fiber on h≥2 vertices, the exact number of **adaptive edge reads** against one lie is
```
h−1+r,    r=min{j≥0 : h+j≤2^j}.
```
With e announced erasures as well, add exactly e. This is the information bound at every h, not just powers of two. At h=9, for example, the bound is 12 reads, whereas the cycle-first strategy uses 13. Here the allowed probes are actual edge parities, not arbitrary binary questions.

## The path gives a special candidate with one remaining lie

Read just the h−1 edges of a spanning path, without the closing edge. In the cut code their outcomes are independent bits and determine a unique cut. Let C be the cut read directly from the received path. The possibilities are:
- C itself, if no lie has yet been used. It still has one lie available.
- One candidate C_i for each path edge i, obtained by correcting that one path outcome. It has no lies left.

For a chord with endpoints of a contiguous path segment, subtract from its reply the XOR of the received path bits on that segment. For C the true discrepancy is always zero. For a C_i it is the exact membership bit of i in the segment. Thus on the ordinary candidates an edge probe can pick an interval in their original order. In particular it can select any desired number of the **currently surviving** ordinary candidates: take the interval containing the requisite initial segment of the surviving list. Edges with one path edge in the interval are repeated reads and are allowed. No arbitrary nonlinear query is being simulated.

## Capacity in the remaining depth

Suppose r queries remain. If C has no lie left, it is a special truthfully-zero option. It and up to 2^r−1 ordinary candidates can be distinguished: choose up to 2^(r−1) ordinary candidates on the one branch, with C staying in the other branch, and recurse. With C absent, ordinary interval bisection has capacity 2^r.

If C still has one lie, its zero branch retains that lie and its one branch uses it. By induction the two branches accommodate 2^(r−1)−r and 2^(r−1)−1 ordinary candidates, respectively. Their sum is 2^r−r−1, and the result for r=0 starts with C alone. Choose a contiguous query interval containing exactly enough of the remaining ordinary candidates to fit both capacities. If a split calls for an empty interval while C remains possible, it can instead be chosen on a path edge no longer representing an ordinary candidate. If all path edges still survive, one need never choose an empty one branch unless the desired capacity is zero; in that base case there is no need to query because C already stands alone. Thus each step is physically implementable by an edge query. This yields the claimed strategy with h−1 initial ordinary candidates, since h−1≤2^r−r−1 precisely when h+r≤2^r.

## Matching lower bound

The adaptive binary one-lie sphere inequality is 2^(h−1)(q+1)≤2^q for total query budget q, by padding the decision tree. For each candidate, its truthful transcript and the q transcripts with one lie at an indicated answer location are distinct; transcripts cannot overlap for different candidates. Putting q=h−1+r gives exactly h+r≤2^r. For e announced erasures, repeat erased probes immediately to prove the additive upper bound. For the lower bound have the adversary erase the first e probes: those answers reveal nothing, and after them there is still the full one-lie decision problem.

This addresses the full-support cut component. If some vertices are outside the support of the rank-one reduction, their raw bits appear as independent singleton channels, and the allocation of a shared lie between those and the cut itself is a separate optimization. Nor does the result cover two lies, unknown-generator stencil recovery, or actual prime gaps.
