# Erdős #151 beyond triangle selectors: exact modular compression
2026-12-22. A direct safe-set theorem and counterexample reduction, not relying on any edge coloring of the graph being studied. This is complementary to [sealed light-tree selector elimination](https://github.com/eliottcassidy2000/math/commit/e2a6e920e3987f5ec1a51fcf1d6350b7a9d2cc49). The original clique-transversal conjecture is [Erdős–Gallai–Tuza 1992](https://doi.org/10.1016/0012-365X(92)90681-5), and remains open here.

Define s(G)=|V(G)|−τ(G), the maximum size of a set containing NO whole nontrivial maximal clique. Define s_*(G) similarly but forbidding *every* maximal clique, including singleton maximal cliques. For a nonempty graph G, let b(G)=|V(G)|−s_*(G) (the corresponding full clique-transversal weight). It is an integer between 1 and |V(G)|. Let H(n) be the minimum independence number of triangle-free graphs on n vertices.

## 1. Exact substitution law
Let Q be a graph without isolated vertices; replace each vertex i by a nonempty arbitrary graph G_i, and join every pair of vertices across modules i,j precisely when ij is an edge of Q. Denote resulting substituted graph G. Set a_i=s_*(G_i), b_i=|G_i|−a_i.

**Theorem.**
s(G)=Σ_i a_i + max_{T safe in Q} Σ_{i∈T} b_i.

Proof. Each maximal clique of G is obtained by choosing a maximal clique C of Q and, in each i∈C, a maximal clique of G_i (including singleton). Conversely such concatenation is maximal; Q has no isolates, so all C have at least two vertices and every resulting clique is nontrivial. For any S⊂V(G), call module i saturated if S∩G_i contains some entire maximal clique of G_i. S is safe iff the set T of saturated modules is safe in Q: a forbidden complete maximal clique of G exists inside S exactly when all modules of a maximal C of Q are saturated. Saturated modules can all be filled (this does not enlarge T), and unsaturated modules can be filled to a_i. Conversely those choices realize every such T. This proves the equality.

In particular compress G_i to an independent clone class of size b_i. If Q[b] denotes the resulting independent blow-up then its safe sets can fill their occupied modules, and
s(G)=A+s(Q[b]), |G|=A+|Q[b]|, A=Σ a_i.
The occupancies in a safe set of Q[b] are exactly safe sets of Q, since maximal cliques choose one clone from each quotient module. This is an exact defect-preserving compression, not a bound from counting triangles.

## 2. Direct theorem for weighted-safe quotients and arbitrary inner graphs
H satisfies H(n+A)≤H(n)+A by adding A isolates to a triangle-free extremizer. So if Q[b] satisfies #151, then
s(G)=A+s(Q[b])≥A+H(|Q[b]|)≥H(|G|).
Thus every quotient family closed under independent blow-ups for which #151 holds is closed under arbitrary substitutions of inner graphs (provided quotient has no isolated vertices). Isolated quotient components can simply be handled as disconnected graphs if they individually satisfy #151.

A particularly transparent sufficient condition is that Q has a triangle-free spanning edge selector H_Q meeting every nontrivial maximal clique of Q. Then construct a triangle-free comparison graph K on precisely |G| vertices, consisting of A isolated vertices plus the independent blow-up H_Q[b]. Its independence number is A+α_{b}(H_Q)≤A+s_{b}(Q)=s(G), since weighted independent sets in H_Q are safe in Q. This directly proves #151, without needing a triangle selector for the interior G_i at all. In particular Q can be ANY triangle-free graph, and the modules can be arbitrarily complicated, high-book, or triangle-edge-Ramsey graphs.

For example take Q=C5 and every module K6. Then G has30 vertices, is certainly not edge-two-colorable without a monochromatic triangle, but a_i=5,b_i=1, s(G)=25+2=27, τ(G)=3. The comparison graph consists of C5 and25 isolated vertices. This is entirely different from coloring all triangle edges; it uses the actual maximal clique structure.

## 3. New counterexample-core reduction
A smallest counterexample to #151 must be connected: safe-set size adds over disjoint union, and H is subadditive by disjoint union of triangle-free extremizers.
Suppose a connected smallest counterexample G has a proper nontrivial MODULE M containing an edge (every outside vertex is adjacent either to all M or none M). Form quotient Q by treating M as one module and every other vertex as singleton. Q connected with ≥2 vertices, hence no isolated vertices. An edge inside M has a nonisolated endpoint, whose singleton subset avoids every maximal clique (including singleton cliques), so s_*(G[M])≥1. All singleton modules have a_i=0. Thus A≥1, and the independent blow-up Q[b] has strictly fewer vertices than G. By smallest-counterexample minimality it satisfies #151. The compression equality then forces G to satisfy #151, contradiction.

**Therefore every proper nontrivial module in a smallest counterexample must be independent.** Such modules consist of false twins. True twin pairs and all nontrivial connected/co-cluster modules are excluded at once. Equivalently the problem reduces to modular-prime quotient graphs with independent clone weights, not arbitrary nested inner structures. This is a direct safe-set reduction independent of the existence of triangle selectors. It does not eliminate false twins or all prime graphs.

As a check, substituting K_m for every vertex of an isolate-free Q gives s(G)=|Q|(m−1)+s(Q) exactly, since b(K_m)=1. More generally Q[modules] has weighted safe size as above even with mixed clique, independent, and Ramsey modules. A join of arbitrary nonempty modules (Q complete, at least two) is another immediate solved class.

## 4. Why this preserves historical rather than superficial analogies
- [Five-by-ten lexicographic tournament product decoding Moore addresses](https://github.com/eliottcassidy2000/math/commit/892951c8ee90ff9a5a2bb8a165fdf26b2e7816da): quotient addresses and fibers yield actual information. Here the fiber invariant is exactly b_i, rather than the module order or number of internal triangles.
- [Sierpiński tournament blow-up gains and Steiner midpoint](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739): recursively nesting a carrier can preserve a coarse invariant but change local counts; the present additive compression tracks exactly what the inner fiber contributes to the safe-set number.
- [March fractal isomorphism via A² and modular decomposition](https://github.com/eliottcassidy2000/math/commit/c920871013f9077bd119dd35fd9a012c5d62739a): rather than enumerate high-complexity modules, compress them before the decisive test. A minimal counterexample must be modular-prime except for independent twins.

This sharpens the distinction between a selector obstruction and an actual obstruction to the clique-transversal conjecture. The remaining hard core is weighted safe sets of prime graphs; the earlier sealed-tree/even-circuit tools operate directly on those.
