# Pure-radix carry threshold for bounded tournament-balance ambiguity

This is an exact complexity threshold for the weighted circulation *relaxation* of tournament two-port reconstruction. It extends [the coordinate-ideal decoder](https://github.com/eliottcassidy2000/math/commit/9862717c35f153b951b64a745251e74af5e5e137) and [the degree-two path and theta compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797966605423239). It does not assert that the weights of an arbitrarily prescribed graph can be realized by actual tournament split tables.

Fix an integer radix b>=2. On a simple directed graph G, a common marked orientation is given and every edge weight is c*b^j for some uniform positive multiplier c and nonnegative exponent j. A binary ambiguity means a nonempty subset of arcs whose weighted indegree equals its weighted outdegree at every vertex. Reversing exactly those arcs preserves the balance vector of the corresponding weighted orientation problem. In actual two-port comparison it is a necessary condition for equal J (not sufficient). All weights may be made even by taking c=2.

## The sharp threshold

For every fixed b>=2:

1. If the maximum undirected degree is at most b, deciding existence of a nonempty binary ambiguity is polynomial: it occurs exactly when there is a directed cycle using a single weight.
2. At maximum degree b+1, deciding the same problem is NP-complete, even though the weights are powers of b times one common factor, are polynomially bounded in the reduction, and deleting a single named return edge makes the graph acyclic.

The first nontrivial thresholds for b=2,3,4 are therefore degree 3,4,5. In particular **pure powers of four are carry-free through degree four; the first possible carry has degree five**. This is a statement about this precise balance model, distinct from cubic Moore existence, Platonic solids, and Fermat primality.

### Low-degree proof and local gate classification

Divide out c. At a vertex, the two sides of the selected-edge weighted balance equation are sums of powers of b. If there are at most b selected incidences total, either both sides have fewer than b terms or one side is empty. In a nonzero balance the latter is impossible. Thus there are no radix carries: equality of the integers is equality of the term counts at each exponent. Every single-weight selected subgraph is separately a directed circulation and contains a directed cycle. Conversely any such cycle suffices.

At maximum degree b+1, a local balance with unequal exponent counts must have exactly b terms on one side and one on the other. The b powers sum to a single power only if all b terms are equal and the opposite term is the next power: taking the minimum exponent, its multiplicity must be divisible by b, hence exactly b. Thus the only mixed-weight local gate is

    b^j + b^j + ... + b^j = b^(j+1)    (b terms).

Every one of the b+1 incidences of such a gate must be selected. The permitted orientation is a full fan-in or fan-out. At every other vertex conservation holds within each weight. Direct enumeration of signed local stencils in degree <=b+1 with exponents 0,1,2 for b=2..5 gave 30,408 balanced assignments, of which 72 involve a carry, all exactly the stated pattern (including permutations and sign choices). The proof is independent of the exponent bound.

### Hardness at the first carry degree

Reduce from exact cover by triples, which includes the perfect three-dimensional matching problem of [Karp (1972)](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf). An instance has 3m elements and permitted triples. Fix s=b^r>=3: use s=4 for b=2, and s=b for b>=3.

First convert to uniform exact cover of s-sets. Add s-3 disjoint pools each of m new elements. Extend every permitted triple by one element from each pool, in all possible combinations. There are polynomially many extended sets for fixed b, and an exact cover is equivalent to covering the original triples: a cover of the triples can assign each pool bijectively to its m chosen triples. Pad by disjoint groups of s fresh elements, each with its own sole allowed set, until the number of required selected sets is m'=b^t. Now the universe size is s*m', a power of b. All instances with an element having no allowed containing set can be mapped to an obvious no-instance.

Build a feed-forward directed graph with one return edge:

* The return edge of weight s*m' points from collector root to supply root. A full b-ary equal splitter tree divides that weight into m' source lanes, each of weight s. Each split vertex has one incoming weight b^k and b outgoing weights b^(k-1).
* Each source lane may select any one permitted set. Use a private binary distribution tree with weight s on each edge. For each set use a separate binary collecting tree of the same weight, receiving one possible edge from each source's corresponding leaf. Every internal distribution or collection vertex has degree at most three. Conservation at an equal-weight binary fork chooses exactly one child if its input is selected; at a merger at most one child may be selected. Thus each active source chooses precisely one set and each set receives at most one active lane.
* A set's weight-s input feeds a b-ary splitter tree into s unit outputs, one per member of that set. This forces all or none of those member lanes.
* For each universe element receive its possible membership lanes through a private equal-unit binary collecting tree. This permits at most one selected membership. Join all s*m' resulting unit element outputs by a full b-ary weighted collecting tree ending in the return edge at the collector root. The tree forces all its unit leaves if its root edge is selected.

All routers and tree vertices are separately named (subdivide trivial links if needed), so the graph is simple, max degree b+1. Apart from the return edge a topological order is supply -> selection -> set -> element -> collection. The number of arcs is polynomial, and all weights are <=s*m'. Multiplying by c changes no feasibility.

A nonzero weighted circulation must use that return edge, because the remaining graph is a DAG and the weights are positive. Its presence forces all m' source lanes and all s*m' element outputs. A set is chosen at most once, each chosen set gives all its members, and every element is supplied exactly once. This is a uniform exact cover. Conversely an exact cover assigns the m' source lanes bijectively to its chosen sets, routes each through the matching named distributor and collector, then joins the forced member lanes. Together with the return edge this is a nonzero binary circulation. Membership in NP is immediate by checking selected arcs and integer sums. This proves the threshold, without requiring exponentially large weights or multiedges.

## Fixed-parameter algorithm at the first carry degree

Call a vertex an available gate if its entire oriented star has the mixed-weight pattern above. At any other vertex the selected edge counts must separately balance at every scale. At an available gate, all incident edges must be selected or all must be absent (its star has no same-weight input-and-output pair).

Let there be g available gates. Enumerate which of the gates is active. For each choice, fix their incident edges to 1 or 0, rejecting conflicting fixes. In each individual weight layer impose the forced edges and zero-or-one capacity on other edges. Require zero divergence at the ordinary vertices and the known corresponding forced per-layer divergence at active gates. This is ordinary integral unit-capacity flow feasibility, solvable in polynomial time with lower bounds and demands. There is no compatibility across layers left: only the named gate choices coupled them. Active nonempty choices already yield nonempty circulation; for the all-inactive choice use the single-weight directed cycle test after removing inactive gate edges. This gives an exact 2^g poly(size) decision and construction, even when the monochromatic cycle rank is enormous.

Independently, on an arbitrary weighted residual graph of cycle rank r, a spanning forest and the r chord bits determine the rest uniquely by weighted cut sums, yielding an at most 2^r candidate enumeration for fixed direction choices and a prescribed endpoint imbalance. The carry-gate parameter can be much smaller than r in pure-radix systems. The user's degree-two vs degree-three Moore theme suggests a useful future #151 test: if a cubic marked page transport can be represented as pure powers of three, then mixed-scale circulation is excluded outright there. This note does not construct such a transport for #151.

## Archive crossings

* [The 27 Collatz inverse-circle and Berggren spine](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf): F(x)=4x+1 adds actual ternary phase without a third outgoing edge. Pure base-four balance now has an exact independent no-carry degree bound.
* [The two-rail 65/Petersen Moore comparison](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7): a degree increase and a second arithmetic orientation occur at different thresholds. Here the degree-four-to-five jump is precisely what permits a pure radix-four carry, not plausibility from the shared number five.
* [The guarded ternary Ferrers center and 998001 clock](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md): a fixed center remains an exact embedding while live choices require a guard. The selected gate register similarly separates free monochromatic flow from the few joint carry choices.

Scope: NP-completeness of the general weighted balance relaxation at the threshold, not a complexity lower bound for computing full J or a proof that any hard instance is realized as a tournament two-port chart. No conjecture resolution claimed.
