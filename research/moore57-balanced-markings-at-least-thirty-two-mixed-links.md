# Balanced Moore markings require at least 32 mixed links

**Conditional on a degree-57 diameter-two Moore graph.** Mark arbitrary balanced halves at each rooted branch, counting a whole-half swap as clean. There must be at least 32 mixed matchings. This extends the [31 bound](moore57-all-affected-thirty-mixed-links-impossible.md) and does not settle existence.

## A clean branch

At exactly 31 mixed links, the [star and degree-two bounds](moore57-clean-anchor-forbids-isolated-defect-cycles.md) leave only 15 or 20 affected branches: for 9≤t≤56 check that the larger of ceil(t ceil(56/(t−1))/2) and ceil(9t/8) exceeds 31 except at 15 and 20. The [local route argument](moore57-thirty-mixed-links-cannot-have-clean-branch.md) rules out any cubic star with more than 28 clean branches. At t=20, the minimum degree is three and only two degrees above 3·20 are available, so a cubic star exists, contradiction.

At t=15, minimum degree is four and at most two vertices have higher degree. The same local argument for a four-valent star with 42 clean branches shows its four mixed neighbors have identical mixed neighbor sets, hence equal degrees. There cannot be four high-degree neighbors, so every degree-four vertex has only degree-four neighbors. The higher-degree vertices could only meet one another, impossible with at most two. At least one high-degree vertex is required because 2·31>4·15.

## No clean branch

Use the [compression A and leakage Gram matrix G](moore57-all-affected-thirty-mixed-links-impossible.md), where G=56I−A−A². Isolated-pair vertices have common positive diagonal leakage g and no off-diagonal G entries. Every G-eigenvector of eigenvalue h≠g, as well as its image under A, is supported on the special subgraph S left after deleting isolated pairs. Also G is block diagonal by components of the mixed graph.

Support bound: let x be a unit G-eigenvector of value h≠g supported in r branches of S, and let s=|S|. On the r marked coordinates the symmetric principal block of A has norm ≤r−1 since its diagonal is zero and entries have magnitude ≤1. Each of the remaining s−r coordinates of Ax has squared magnitude ≤r by Cauchy–Schwarz. Therefore
```
56−h = ||Ax||² + <x,Ax> ≤ (r−1)²+r(s−r)+(r−1)=r(s−1).
```

The total excess of the mixed degrees above one is five. A special component with v vertices spends at least v−2, so s≤15. A three-vertex path gives a G-kernel vector supported on its two endpoints by the [path calculation](moore57-all-affected-thirty-mixed-links-impossible.md#a-three-vertex-path-produces-a-kernel). Putting h=0 and r=2 in the support bound would give 56≤28, impossible.

Every remaining special component spends at least two excess. There are at most two; with one, s≤7; with two, s≤9 and each component has size at most five. On a tree component of at most seven vertices, ||G||≤6: the block norms of L are dominated by the component adjacency, whose eigenvalues come in opposite pairs, and the trace of its square is twice its edge count. A cyclic component has at most five edges (its excess 2e−v is at least e), so ||G||≤10 from the trace of its adjacency squared. Thus any special G-eigenvalue h is at most ten. Choose an eigenvector of h≠g in a single component; then 56−h≥46 but r(s−1)≤42 in the one-component case and ≤40 in the two-component case. Hence G=gI.

A special component then cannot have a leaf: its incident edge alone contributes g, forcing its neighbor to have no other mixed edge. With excess five the only remaining special graph with minimum degree two is a five-cycle. Two cyclic components would expend at least six; a simple component with at least two cycles would also expend at least six. Along the odd cycle each edge must have leakage g/2, since incident leakages sum to g. On isolated pairs the edge leakage is g. The [same finite exchange equation as at 30](moore57-all-affected-thirty-mixed-links-impossible.md#one-special-component) forces g=48/49. Thus A satisfies a rational irreducible quadratic with discriminant 10833/49 on a rational space of odd dimension 57, impossible.

The support bound is reusable for a single localized leakage eigencolumn. It does not require a vector that is simultaneously an eigenvector of the mixed graph's compressed adjacency.
