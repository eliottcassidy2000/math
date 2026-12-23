# Transitive tournament formula normal forms and exact sensitivity ledger

Read the mathematical sensitivity and XOR distinction opening of [note 151](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas/README.md). We consider a separate natural Boolean function on the tournament metagraph: TRANS_n=1 iff the tournament is transitive. No claim about majority formulas of unrestricted depth or cryptographic applications.

Let m=C(n,2). Every positive board is one of the n! marked total orders.

## All positive Boolean cubes, and exact DNF

**Theorem.** A subcube of the m arc variables lies entirely in TRANS_n iff its free variables form disjoint consecutive pairs in one of its total orders, with every other arc fixed as that order. Necessity: freeing an arc between nonconsecutive sites lets one reverse it alone and create a cyclic triangle. If two free consecutive arcs share a site (three consecutive sites), reversing both also creates a cycle. Sufficiency: reversing disjoint adjacent pairs just swaps the two sites of each pair; all 2^k orientations are total orders.

Consequently the number of k-dimensional positive subcubes is precisely
 n! * C(n-k,k) / 2^k.
Indeed the free edges choose a matching of k edges in the consecutive-position path P_n, and each subcube counted this way has 2^k total orders. Max dimension is floor(n/2). Moreover prime implicants correspond to maximal matchings, not necessarily maximum matchings. These are literal metagraph tiles, not isomorphism-class counts.

Every DNF term must describe a positive subcube, so at least n!/2^floor(n/2) terms are needed. This is attained by partitioning the order positions into consecutive pairs (1,2),(3,4),..., and the last singleton if odd. Enumerate arrangements of unordered pairs in these fixed ordered positions; all such terms have m-floor(n/2) literals and cover disjoint subcubes. Thus both exact minimum number of terms and literal count are
 n!/2^floor(n/2),   (m-floor(n/2))*n!/2^floor(n/2).
For n=2 the function is constant and the one empty term is allowed.

## Exact CNF: atom argument

A clause of any CNF expressing transitivity forbids a partial orientation containing a directed cycle, since an acyclic partial orientation has a topological ordering and hence transitive completion. Conversely any such clause forbids only nontransitive full boards.

For each of the two orientations of any labeled triangle, place that cyclic triple as a consecutive block in an otherwise ordered tournament. This board has just one directed cycle (its only nontrivial strongly connected component is the triangle); no other triple or longer directed cycle exists. Some clause must forbid it, and that clause must include the three named arc requirements of this cyclic triangle. A single clause cannot forbid two of these witnesses belonging to distinct cyclic triangles: it must prescribe a directed cycle present in both, impossible. Hence at least 2 C(n,3) clauses, each of width at least 3. The obvious forbid-each-oriented-triangle CNF attains both bounds. It is exact minimal literal count 6 C(n,3), compared with factorial-size DNF.

This contrasts the topological transitive-to-intransitive threshold as a *real* normal-form asymmetry; neither bound extends to general nested formulas merely by counting clauses.

## Exact sensitivity distribution

At each positive total order, reversing one arc preserves transitivity precisely for the n-1 consecutive pairs. Sensitivity is s=m-n+1.

A negative board has positive sensitivity iff it is obtained from a positive one by one arc reversal. If the reversed edge spans two positions (three consecutive sites), the resulting board has a single cyclic triple; any of its three arc flips repairs it and there are exactly three neighboring positive orders. If it spans at least three positions, there are at least two triangles containing the reversed edge (one per intermediate site); their only common edge is that reversed edge. A single repairing flip must hit every cyclic triangle, so that edge is the unique repair. All other negative boards have sensitivity zero.

Count edges from the n! positive boards. Span two contributes n!(n-2) directed boundary incidences, so n!(n-2)/3 negatives of sensitivity 3. Longer spans contribute n!(n-2)(n-3)/2 negatives of sensitivity 1. Thus for any real alpha>0 the exact uniform sensitivity moment is
 2^(-m) n! [ (m-n+1)^alpha + (n-2)*3^(alpha-1) + (n-2)(n-3)/2 ].
For n=2 the expression is zero. The adjacent-layer spectrum has degrees {1,3} on negatives, unlike majority's large shared boundary degree; the local geometry tells which sensitivity arguments can actually pay a formula bound.

## Replay

Exhaustively examined all ternary fixed/free partial boards through n=5 and checked every completion of each putative positive cube (3,27,729,59049 partial boards n=2..5). Exact dimension counts:
```
n=2: 2,1
n=3: 6,6
n=4: 24,36,6
n=5: 120,240,90
```
For n=5 the optimal DNF has 30 terms, 240 literals; the CNF has 20 clauses, 60 literals. This is marked positive-cube geometry, not the 64-tile size-five quotient.

## Archive joins
- [Forest missing-comparison fibers](https://github.com/eliottcassidy2000/math/commit/97e0f2e35a207335ac6ccef0fcea4a78176b86d8): an unrestricted fiber permits caterpillar geometry; requiring every independent completion to remain transitive reduces precisely to an adjacent matching.
- [Rooted score-one defect](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md): intrinsic triangle marks identify the smallest exceptional strongly connected block.
- [Pinned top transitive parity monomials](https://github.com/eliottcassidy2000/math/commit/da4fd668d618fd112bc3e4cde4f35ca473118d3b): that algebraic forest structure computes parity degrees, while the present matchings describe exact true cubes.
- Kaczynski's recent minimum feedback-set contact census and Riemann's earlier cycle-conflict hypergraph give separate marked-deletion and shared-constraint readings. This establishes the full all-size DNF/CNF dichotomy for the transitive corner of the metagraph, not Chan-Pak.
