# 218 revisit — Essential covers with three-variable rows: exact bound, and doubled-tree rigidity at full equality

Source [smallest essential cube cover](https://github.com/anthropics/crypto-notes/tree/main/notes/000218-cube-essential-cover-size), tree ea371bf413adeb2f20a1194114c5498ca3278363. The source uses permanent splitting to force a crowded set, freezes its variables at a witness outside, and iterates; global n<=2m-2. Earlier sessions and peer [tight essential-cover deletion rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/crypto-notes-tight-essential-cover-tournament-deletion-rigidity.md) obtained two-forest support conditions and pair rigidity when m-1 rows are pair-supported. The new theorem classifies maximal covers whenever each variable occurs in exactly two rows, and solves the optimal maximum dimension when EVERY row has support at most three. No claim about all unrestricted extremizers.

Three archive roots: [essential-cover-two-forest-support-and-quotient-guard.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/graph-theory/essential-cover-two-forest-support-and-quotient-guard.md); [cactus-cycle-bond-units-exact-field-degrees.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cactus-cycle-bond-units-exact-field-degrees.md); [crypto-notes-tight-essential-cover-tournament-deletion-rigidity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/crypto-notes-tight-essential-cover-tournament-deletion-rigidity.md). The first gives matroid two-forest support, the second exact cactus block charges, third the tight deletion signature; here the physical support graph is forced all the way down to cactus by a permanent calculation.

## Lemma: degree-two-variable covers are cancellative cactus graphs

Each variable in an essential cover occurs in >=2 rows: if only one row uses it, fixing a private witness of that row and flipping the variable avoids every row, contradiction. Suppose exactly two rows per variable. Build the row graph (vertices equations, variable edge joins its two nonzero coefficient rows). It is connected: otherwise component variable sets disjoint, and if every component had an uncovered assignment they combine; one covering component alone would make other rows redundant.

For every simple cycle C (including digons), take the coefficient product ratio R(C)=product over edges a_tail/e / a_head/e in cyclic direction. NECESSARILY R(C)=-1. Otherwise extend C by tree edges to a spanning unicyclic subgraph of the connected row graph. The permanent of its square coefficient matrix factors by stripping leaves and then has precisely two cyclic assignments, with nonzero sum because R(C)!=-1. The degree-m squarefree monomial on those variables in the product of all m affine equations has exactly this nonzero permanent coefficient. Boolean grid interpolation/Combinatorial Nullstellensatz shows a point avoiding all equations, contradiction. The cancellation condition itself forbids a theta: ratios along three internally disjoint paths between two vertices must give -1 for all three quotients, impossible (two negative quotients force the third positive). A connected graph without theta has every edge in at most one simple cycle: if an edge lies on two cycles, follow them from divergence to reconvergence and obtain three internally disjoint paths. Thus the graph is a cactus. In a cactus n=m-1+c, c=# cycle blocks; n<=2m-2, with equality iff every block is a digon and no bridge (sum of cycle lengths minus one plus bridges gives m-1).

## Full equality classification in the degree-two-variable family

At n=2m-2 the support graph is a tree with each edge doubled. Each parallel pair joins two equations, and their 2x2 coefficient permanent is zero. We prove both rows have coefficients of equal absolute magnitude within that pair, and each equation passes through the midpoint of its incident cube.

Take a leaf row, with paired variables x,y. Fix a private witness for its neighbor row. Those two bits avoid the leaf equation at that witness. Other rows do not depend on x,y, so for EVERY leaf-avoiding assignment to x,y, the neighbor must vanish with the other witness bits held fixed, by cover. Its pair contribution is thus constant on all leaf-avoiding assignments. Any nonzero linear form in both bits has at most two assignments at a fixed value, so the leaf must itself vanish on at least two assignments; it can vanish on only two, necessarily a diagonal. This forces its two coefficient magnitudes equal and its threshold the midpoint value. Permanent cancellation forces the neighbor coeffs equal magnitude with the opposite relative sign, so on the complementary pair states neighbor contribution is exactly its midpoint value. Remove leaf and pair, subtract that constant from the neighbor RHS. Reduced cover remains essential: cover follows by any leaf-avoiding pair, and private witnesses of other rows project because leaf false in each. Induct until one constant equation, which must be zero. This proves midpoint condition and equal magnitudes pairwise for the entire original cover.

Conversely choose any doubled tree, with nonzero pair coefficients of equal magnitudes at each endpoint and opposite relative signs (scales arbitrary), and midpoint RHS per row. For every pair state exactly one endpoint's centered pair contribution vanishes. Orient the corresponding tree edge from the nonzero endpoint to the zero endpoint. A sink has all contributions zero, giving cover. To give any vertex a private witness, orient all edges toward that vertex, choose each pair accordingly; every other vertex has just one nonzero contribution, hence only root equation vanishes. Thus all such systems are essential. This extends pair-rigidity from stars (one final sum) to arbitrary trees, and characterizes all full-size covers in the physical degree-two-variable family.

## Exact three-variable support theorem

For m>=2 with every row involving at most THREE variables, maximum dimension of an essential cover is exactly
 n_max(m)=floor((3m-2)/2).
As a preliminary bound every variable occurs >=2, so 2n<=3m. If m even and n=3m/2, all variables occur twice and every row degree3. Its row graph must be cactus of max degree3. Distinct cycles in such a graph are vertex-disjoint (sharing a vertex would require degree>=4), thus c<=m/2 and n=m-1+c<=3m/2-1, contradiction.

If m=2k+1 is odd, candidate n=3k+1 requires total incidence between 6k+2 and6k+3. If every variable appears twice, cactus gives n<=m-1+floor(m/2)=3k. Else exactly ONE variable appears in three rows and all rows support3. Freeze this variable a at 0 or1, leaving all remaining variables degree2 and the three marked rows degree2, all unmarked rows degree3. The residual row graph need not a priori be connected. Each component must be uniquely covering for at least one a-value: take any original row's private witness; other components have uncovered assignments in that a-slice, so its own component must cover. Consequently there are at most two components, each cactus by the permanent argument (use the covering a-slice, which need not even be irredundant internally for the cycle obstruction). Total residual edges=3k, and for b components the max-degree3 cactus bound is edges<=m-b+sum floor(v_i/2)<=3k+1-b, forcing b=1. The remaining connected graph is cactus with k vertex-disjoint cycles on 2k+1 vertices. Thus either all k cycles are digons with precisely one vertex outside cycles, or one triangle and k-1 digons. Contract every cycle into one block vertex; the bridges form a tree, with every digon block of degree<=2. For k>=2 there is at most one non-digon block, hence a leaf digon. Its row with no bridge has degree2, so is one of the marked rows carrying a. In BOTH frozen slices the residual cover is essential: take a minimal subcover; if proper, connectedness gives an edge with one included endpoint and one excluded, hence a variable occurring only once in that minimal subcover, impossible. The leaf-private-witness argument above forces its fixed-slice equation to have midpoint RHS for both values of a. But a has nonzero coefficient in that row, contradiction. For k=1 the only possible residual graph is the triangle (digon+bridge would have a degree-one row). Each triangle equation has two variables, so avoiding it is a surjective two-bit relation. If any row avoids three or more states, compose relations around the cycle: all relations have full projections; a two-state relation is a permutation, and at least-three-state relation composed with any surjective two-variable relation has at least three pairs (each original row and column has a neighbor; check the one full row/two columns case directly). The cycle then has a diagonal in composed relation and is satisfiable. Thus every row must forbid a two-point diagonal, pinning its midpoint in both a-slices, contradiction. This proves n<=3k for odd m as asserted.

Construction: take k pair gadgets (x_j,y_j), rows L_j=x_j-y_j+3 t_(j-1) and R_j=x_j+y_j-1+3(t_j-1); omit a term if the corresponding bridge t does not exist. For m=2k, bridge bits t_1,..,t_(k-1); for m=2k+1 use t_1,..,t_k and add the unary equation t_k=0. Every row is set equal to zero. In each pair exactly one zero condition is intrinsically active when its corresponding bridge term is zero. Avoiding both rows forces t_1=0 from left end and prohibits a transition 0→1 in every interior pair; right end forces last bridge=1 (or unary forces t_k=1). Contradiction. For a unique private witness of either row at block j, take all previous t=0 and all subsequent t=1, so just its two conditions are enabled; choose pair making desired row zero and other nonzero. Other blocks have at most one enabled condition and can avoid that by the opposite pair state. For the optional unary witness all t=0 allow every pair to avoid both. All coefficients named, support <=3, variables n=3k-1 or3k. Exact exhaustive replay m=2..10:
```json
[
 {
  "m": 2,
  "n": 2,
  "vertices": 4,
  "witnesses": [
   2,
   2
  ]
 },
 {
  "m": 3,
  "n": 3,
  "vertices": 8,
  "witnesses": [
   2,
   2,
   2
  ]
 },
 {
  "m": 4,
  "n": 5,
  "vertices": 32,
  "witnesses": [
   4,
   4,
   4,
   4
  ]
 },
 {
  "m": 5,
  "n": 6,
  "vertices": 64,
  "witnesses": [
   4,
   4,
   4,
   4,
   4
  ]
 },
 {
  "m": 6,
  "n": 8,
  "vertices": 256,
  "witnesses": [
   8,
   8,
   8,
   8,
   8,
   8
  ]
 },
 {
  "m": 7,
  "n": 9,
  "vertices": 512,
  "witnesses": [
   8,
   8,
   8,
   8,
   8,
   8,
   8
  ]
 },
 {
  "m": 8,
  "n": 11,
  "vertices": 2048,
  "witnesses": [
   16,
   16,
   16,
   16,
   16,
   16,
   16,
   16
  ]
 },
 {
  "m": 9,
  "n": 12,
  "vertices": 4096,
  "witnesses": [
   16,
   16,
   16,
   16,
   16,
   16,
   16,
   16,
   16
  ]
 },
 {
  "m": 10,
  "n": 14,
  "vertices": 16384,
  "witnesses": [
   32,
   32,
   32,
   32,
   32,
   32,
   32,
   32,
   32,
   32
  ]
 }
]
```
Symmetric support-2 special case: connected row/variable incidence plus variable degree>=2 gives n<=m; cycle equality requires signed inconsistent two-bit matching, giving even/odd parity cycles, attained for n=m>=2 via n binary diagonal constraints (two parallel diametrically opposite diagonals if n=2). The support-3 result is a genuine transition n=m to n~1.5m versus unrestricted n~2m. No crypto application or proof of Gilbreath asserted.

Next 219.