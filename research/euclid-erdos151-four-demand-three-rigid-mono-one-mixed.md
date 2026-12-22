# Erdős 151: three rigid monochromatic forest demands plus one mixed demand

This closes a concrete mixed branch of the four-demand residual. It is a companion to [four-monochromatic conditioned-cut](https://github.com/eliottcassidy2000/math/commit/e7c73fd3b595d8d0fb84a439bc8c114ea7a3b1a9) and [the unrestricted three-demand theorem](https://github.com/eliottcassidy2000/math/commit/e5844da4b53c15395daa8a97d521ee303ab6d4da).

**Theorem.** For any forest seed S in any finite host G, fix its bipartition X,Y. Let at most three unhit original maximal monochromatic cliques each have exactly one safe chord. Let E be one further mixed unhit original maximal clique. Then all demands admit simultaneous safe-chord repair. No degree, page, or clique-size bound is required.

Proof. Let F be the at most three forced safe chords. They and S form a triangle-free graph by the earlier three-demand theorem. If E contains one, it is already hit. Assume not. Write A=E∩X,B=E∩Y. By exchanging shores assume that at most one of F lies in Y (if there are fewer than three, choose the shore convention similarly). If we cannot add a cross chord ab of E to S+F, then it forms a triangle with one forced chord and one S-edge: a triangle with two same-shore edges and one cross edge is impossible. The forced chord's maximal clique has a unique safe chord and this chord conflicts with ab. The rigid-conflict lemma gives:
```
d_S(a,b)=5,
and the blocking forced chord is either
(a,z_b) where z_b is the neighbor of b on the path toward a,
or (b,w_a) where w_a is the neighbor of a on the path toward b.
```
In particular if any a,b do not have tree distance five then the cross chord repairs E, so assume all cross distances are exactly five.

### At least two Y-side vertices in E

If B has a safe pair, adding that pair works: at most one F-edge on Y means two selected same-shore edges cannot form a triangle there, and no triangle involving S can mix two same-shore edges. Otherwise all B pairs have distance two, so they have a common S-neighbor z in X. For any a, the distances to all b are five: choosing two b vertices and applying the tree midpoint property gives d_S(a,z)=4; z is the neighbor of every b on the path toward a. Thus a blocking X-chord for any cross edge from this row is necessarily az. If every a has forced chord az, then z joins every vertex of E (by these host chords and its S-neighbors in B), contradicting maximality. Thus there is some a without az among F. Any blocking chord for a cross from this row must lie in Y, incident to the corresponding b and a neighbor of a toward z. There are at least two distinct b, but at most one forced Y-chord. Such a chord cannot block both b rows as its other endpoint is necessarily outside B (otherwise E already contains it). One cross remains safe.

### Exactly one Y-side vertex b in E

Root S at b. All a∈A have depth five. The only possible blocking Y-chord (if one exists) is b-w with w at depth four along the path to a, so it blocks precisely a subset R which consists of children of w. (If the sole Y-chord is not incident to b or not such a depth-four vertex, set R empty.) Let L=A\R. Every a∈L must be blocked by an X-chord a-z(a) in F, where z(a) is its depth-one ancestor and hence neighbor of b. These are distinct chords for different a. If L is empty, w joins all a by S and b by the forced chord, extending E, impossible.

If R is empty, all A have assigned X-chords, and |A|≤3. If |A|=1, E is a maximal edge ab but z(a) extends it, contradiction. If all z(a) coincide, that common z extends E. Otherwise pick a,a' with distinct depth-one ancestors. They have distance ten, so aa' is safe. Their assigned forced chords have different other endpoints. If |A|=3, all three forced slots already serve A, so no two X-chords can form a triangle with aa'. If |A|=2, at most one extra forced chord exists. It could complete a triangle with aa' only by joining one of a,a' to the other's z; but that z would join both vertices of A and b, extending E. Hence aa' can be added.

If R is nonempty, one forced slot is in Y, so |L|≤2. Choose a∈L and a'∈R. Their depth-four parents differ, so aa' is safe. If |L|=2, both remaining forced slots are the two X-chords serving L, so no forced X-chord touches a' and aa' cannot form a new triangle. If |L|=1 and |R|≥2, choose a'∈R not touched by the possible extra X-chord; that extra chord cannot lie inside E and therefore touches at most one R site. Again no new triangle. Finally for |L|=|R|=1, two F-edges could form a triangle with aa' only if the extra X-chord joins a' to z(a); then z(a) extends E as above. Thus the same-shore chord repairs E.

All cases contradict failure. QED.

The theorem says that a four-demand obstruction with just one mixed clique cannot have all three monochromatic demands singleton-safe. The actual challenge now requires at least one monochromatic demand with a genuine choice of safe chords, or the two-mixed/two-mono split. This is not a proof for all mixed four-demand blocks.

Independent stress: 400,000 random trees plus three selected rigid midpoint triangles and one mixed candidate on 8–18 vertices yielded 8,893 distinct maximal/unhit tests, no failure of repair with the three forced chords and one chord of E. The random check is supplementary; the geometry proof is exact.

Three archival lenses:
* [Rooted four-cycle line-graph observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps the shared endpoint and its local incidences. Here the only blocker is a specific penultimate path vertex.
* [Marked Collatz first-spill exact odd-budget negative tree](https://github.com/eliottcassidy2000/math/blob/f5d54e9568204aa2fac704031d16ca93f485d79a/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md#addendum-the-all-seed-bound-and-every-attaining-residue-class) prices an exact-length path and its terminal register; the present distance-five rule is a literal forest metric constraint, not arithmetic drift.
* [Off-row raw square chords and one marked dyadic level](https://github.com/eliottcassidy2000/math/blob/165e7bc374614cdd675373015a6966eff1cd23a3/research/ramanujan-collatz-off-row-raw-square-chords-one-dyadic-level.md) distinguishes actual raw contacts from translated/congruential ones, here the ancestor equality versus a merely compatible parity projection.

These provide new tests for Weil's greedy Hall forest residual. The original Erdős #151 conjecture remains open.
