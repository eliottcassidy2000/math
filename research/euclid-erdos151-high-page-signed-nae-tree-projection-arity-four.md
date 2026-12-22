# Erdős 151: exact high-page projection by signed NAE tree components

This compresses the high-page core left by [Hadamard's read-twice decoder](https://github.com/eliottcassidy2000/math/blob/48c52b6755416c31bc2ef989bd80230360b41b49/research/hadamard-erdos151-two-page-unit-propagation-and-interval-matching.md). It treats feasibility, not minimum flip costs. In particular it does not conflate the projected logical clauses with Riemann's weighted min-cut tables.

## The exact projection

Let C be any finite monotone NAE-3 system with distinct variables in each triple. Mark a set H of retained variables containing all variables of occurrence ≥3. The remaining variables are low. Form the low-variable dual graph on clauses: a low variable of occurrence two is one named edge between its two clauses (parallel dual edges allowed), and an occurrence-one low variable is a private free port. The high incidences remain named boundary ports.

**Theorem.** A high word extends iff it satisfies the following list of signed NAE clauses. For each connected component T of the low dual that is a tree and has no private free port, choose its bipartition chi:V(T)→{0,1}; emit exactly one NAE clause on the high incidences, replacing high literal h at site t by h XOR chi(t). All other components impose *no restriction at all*. A component with k clause vertices emits k+2 literal incidences before repeated names are simplified. If any retained variable occurs at both signs in an emitted clause, that clause is automatically satisfied and vanishes. Repeated same-sign names can be merged. Fixed high pins can simply be substituted in the final system.

Proof via exact signed elimination. Suppose a low x appears in two NAE constraints, written NAE(A,x) and NAE(B,x XOR delta), after possibly complementing whole clauses. For concrete values of the other literals, if A or B is nonconstant its constraint imposes no restriction on x. If A is constant a, it forces x=1−a; if B is constant b, it forces x=1−b XOR delta. The sole conflict is when both are constant and a=b XOR delta XOR 1. Consequently
```
exists x [NAE(A,x) AND NAE(B,x XOR delta)]
 = NAE(A, B XOR delta XOR 1).
```
Here the right-hand complement acts on every literal of B. This identity holds even if A and B contain overlapping named variables, or mixed signs. Eliminate the low variables along any spanning tree of a connected dual component, without simplifying repeated names until the end. Each elimination flips one whole shore for the unsigned initial system, so the final clause carries the spanning-tree bipartition. Its length is 3k−2(k−1)=k+2. In a closed tree component there are no remaining low variables and this is exactly the stated boundary condition.

In any cyclic component at least one non-tree low variable remains, with one or two literal occurrences; a component with a private free port also retains a low literal. The final clause has length ≥3 and that low name occurs at most twice. Hence there is another distinct variable in the clause. Regardless of the values of every other variable, we may choose the remaining low variable so that two literals differ (if it appears at both signs the clause is already true). Thus the component is unconstrained on its high boundary. Reversing the elimination decisions yields actual original edge colors. This proves all assertions, including compatibility across components sharing high names. No planarity assumption.

### The graph-specific arity gain

Now let C be the actual triangles of a simple K4-free graph, so two distinct clauses share at most one edge variable. In the above projection **every nontrivial closed tree component of ≥2 triangles either vanishes or has at least FOUR distinct high names**. A singleton component of course can retain an NAE-3 on three high edges.

Proof. At every leaf of a closed dual tree there are exactly two high incidences, distinct. Different leaves cannot have the same pair (two physical triangles cannot share two edges). A tree of at least two vertices has at least two leaves, so a nonvanishing projected clause with ≤3 names has exactly three; leaf pairs are distinct and their union includes all three. Because any two different pairs of a three-element set intersect, their leaves must have the same bipartition parity, else some repeated high name would occur at opposite signs and the clause would vanish. Consequently all three high names occur only at this common parity. Every degree-two tree vertex has one high incidence, hence cannot lie at the opposite parity. The number of leaves is at most three. If there are two, the tree is a path: two vertices have opposite leaf parities, and any longer path with equal leaf parities has a degree-two neighbor of a leaf at the opposite parity. Both impossible. If there are three leaves, the tree has a unique degree-three branch vertex and three arms. The leaf's neighbor, being of opposite parity, must be that branch vertex rather than a degree-two vertex. All three arms thus have length one: it is K1,3.

Write the three high names A,B,C. The three leaf triangles contain precisely the pairs AB, BC, CA, with three distinct low third edges. The physical edges A,B,C pairwise meet, so they form either the three edges of a triangle or a three-edge star. In the triangle case the third edge of each pair is itself another high name, contradiction. In the star case the three low edges connect the three star leaves pairwise, which makes K4 in the host. This also contradicts the hypothesis. Thus no nontrivial component produces a genuine relation of arity ≤3. QED.

## Consequences for a real receiver search

This reduces the 3/4-page physical core to a signed NAE hypergraph with:
* only original all-high triangles as ternary clauses;
* clauses of arity ≥4 from all surviving larger closed trees;
* zero constraints from cyclic and open read-twice components.

Every surviving clause retains actual high names and signs, not just its size. The original incidence cap of each high variable is an upper bound for its new occurrence count; identification and cancellation may lower it. Thus one can search on this exact compressed high-page core, without branching on the low edges or enumerating arbitrary high words merely to discover the clauses.

For example, if every low-dual component is cyclic or has a private free port, and there are no all-high triangles, *every* high assignment extends. A singleton all-high triangle and a nontrivial closed tree are different sources of obstruction. This is an exact conditional simplification toward #151, not an assertion that its remaining high core is empty or always satisfiable. Weighted minimum flip repair would need more than the feasibility projection, because distinct low assignments can carry different costs.

## Replay

Generated 1,500 arbitrary monotone systems on 3–10 variables, marked every ≥3-occurrence variable plus additional random names, and compared every high assignment against the complete brute-force projection. All 25,997 high words agreed, with 4,345 tree clauses emitted. The generator may repeat a triangle or have two clauses sharing two variables, so it checks the general theorem, not the K4-free arity gain. The latter is the structural proof above.

Three archive sources: [masked multiplication tensor paired least-rank loci](https://github.com/eliottcassidy2000/math/blob/ec48bbeceeaf3cf5ae8b3e47e62c24ee9b56fb98/research/masked_multiplication_tensor_biclique_slices_and_score_blindness_20261213.md) retains actual named boundary incidence rather than marginal ranks; [oriented block cyclic-deck shuffle lattice](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md) decomposes independent fibers while keeping shared marks; [staircase/primitive fifth-power shift cancellation](https://github.com/eliottcassidy2000/math/commit/63904d73ed3c273fe42775012d9e965f4434eb97) identifies which boundary marks survive eliminating matched terms. Here the exact operation is existential Boolean tensor contraction, and its only surviving components are closed low-dual trees. This is structurally distinct from the private-page interaction graph (which can have an odd wheel or induced C7²). It feeds off Hadamard's two-page decoder and Gauss's high-page-core target. The original [Erdős #151](https://www.erdosproblems.com/151) remains open.
