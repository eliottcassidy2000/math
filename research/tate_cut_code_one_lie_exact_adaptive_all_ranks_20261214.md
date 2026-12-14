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

## Partial support: an exact large-fringe regime

Let h≥2 supported vertices carry the cut code and k≥1 outside vertices carry independent singleton bits, with one lie **shared** across all probes. The exact adaptive cost is **h+2k+1** whenever k≥ceil(log₂ h)−1. For h=1, k≥1 the optimum is 2k+1. With any fixed number of announced erasures add that number, by the same repeat/initial-erase argument. This complements [Hadamard's concurrent full-support result](https://github.com/eliottcassidy2000/math/commit/e451facd498a5a3bf2300b14a69d1645e17423f4).

**Lower bound.** On a wholly truthful transcript each outside bit must be read at least twice: otherwise the other value with one lie also gives that transcript. The support query multigraph must have every nontrivial cut crossed at least twice, by the same alternative-cut argument. Thus at least h support queries are needed; if exactly h, the multigraph is one cycle, with the h=2 version interpreted as two parallel edge readings. Suppose the entire budget were h+2k. Then every truthful path uses exactly that many queries. Flip its final answer. If the final query concerns an outside bit, both values are now possible, with the lie at either of its two reads, and everything else remains fixed. If the final query concerns the support, its query multigraph along the unchanged prehistory is that same cycle. The changed final answer makes its parity odd, so each of the h possible choices of the wrong cycle answer gives a valid distinct cut, with all outside replies still truthful. In either case no further reads remain and ambiguity is unavoidable. The h=1 case is the outside-bit argument alone.

**Upper bound in the stated regime.** Read the support cycle first. If parity is even, all those replies are truthful; take two copies of every outside bit and, if one pair disagrees, read it a third time. The branch costs at most h+2k+1. If parity is odd, use contiguous-arc binary search to locate the wrong cycle answer, then read each outside bit just once (the lie has been used). The branch costs h+ceil(log₂ h)+k, which is at most h+2k+1 when k≥ceil(log₂ h)−1. The other fringe sizes remain a different tradeoff. In particular this does not add a one-lie penalty independently to both the support and its fringe.
