# Erdős 23: absorb defects in the pentagon core itself

November 29, 2026. [Conjectures.io target](https://conjectures.io/problems/erdos23-erdos-23). This extends the [complete-core absorption lemma](../conjectures_io_rational_charts_pentagon_cuts_20261129/README.md). It is an exact sufficient criterion, not the full conjecture.

**Theorem.** A triangle-free \(G\) on \(N\) vertices has five disjoint core classes \(V_i\), indexed mod 5, with smallest size \(a>0\) and \(s\) outside vertices. Suppose each core vertex is missing at most \(\Delta\) neighbors in **each** of its two cyclically adjacent classes. If
\[
15s+37\Delta\le a,
\]
then at most \(N^2/25\) edges need to be deleted to make \(G\) bipartite. The core may have missing edges in all five adjacencies; no assumption is placed on the outside vertices' edges.

**Decoder.** Two incompatible types (equal or at distance 2) share a neighboring core class. Hence no two core vertices of incompatible types are adjacent: each sees all but at most \(\Delta\) vertices of their shared class, which has size \(a>2\Delta\). For an outside vertex \(x\), call \(V_j\) heavy if \(x\) has \(>\Delta\) neighbors there. Two successive classes cannot both be heavy: choose an \(x\)-neighbor in the first and it sees all but at most \(\Delta\) in the second, forming a triangle. Thus the heavy classes form an independent set in the type cycle. Any independent set of a pentagon is contained in the two neighbors of a single type. Assign \(x\) one such type \(i\), or any type if it has no heavy class. All its incompatible contacts with the core now number at most \(\Delta\) per class, including its own.

Call an outside vertex good if it sees strictly more than half of each of its two assigned adjacent core classes, and bad otherwise. A good vertex has no incompatible core contact: an incompatible core vertex sees all but at most \(\Delta\) in at least one of those two classes, intersecting the good vertex's neighbor set there. Likewise two good outside vertices of incompatible types have a common neighbor in a shared core class. Thus:
- all outside–core incompatible edges come from bad vertices;
- all outside–outside incompatible edges touch a bad vertex;
- each bad vertex is missing at least \(a/2\) distinct intended edges to the core.

**Cut accounting.** As in the complete-core lemma, there is a distribution on the five cuts of the full typed pentagon (with all \(N\) vertices assigned a type) whose expected uncut count is at most \(N^2/25\) and that assigns each cut probability at least \(2/15\). A missing intended edge saves therefore at least \(2/15\) in expectation. A same-type incompatible edge costs 1; a distance-two incompatible edge costs at most \(11/15\), because omitting either edge of its two-step type route sends the endpoints to different sides. For each of the \(B\) bad vertices, the outside–core cost is at most \((1+2\cdot11/15)\Delta=37\Delta/15\); outside–outside costs at most \(sB\) total, by charging to a bad endpoint. Missing intended edges save at least \(aB/15\). The inequality cancels the entire defect cost. Once the core classes are given, assign types and try all five cuts.

## From total edits rather than per-vertex defects

Start with any proposed five core classes of minimum size \(a_0\), \(s_0\) satellites, and \(M\) missing core edges among the prescribed adjacencies. Delete from the core (not from the graph) every vertex incident to more than \(\Delta\) missing intended edges. At most \(r=\lfloor 2M/(\Delta+1)\rfloor\) vertices are moved to the satellites, since each missing edge is counted by its two endpoints. The reduced classes have size at least \(a_0-r\); neither of the two per-class defect counts of any retained vertex increases. Thus a sufficient test is
\[
15s_0+16\left\lfloor\frac{2M}{\Delta+1}\right\rfloor+37\Delta\le a_0
\]
for some integer \(\Delta\ge0\), with nonempty remaining classes. A simple weaker test is \(15s_0+2\sqrt{1184M}\le a_0\), choosing \(\Delta=\lfloor\sqrt{32M/37}\rfloor\); for \(M=0\), choose \(\Delta=0\). The hypotheses imply nonempty reduced classes when \(a_0>0\). This proves an actual neighborhood result with quadratic edit allowance. It does not prove that every difficult graph can be decoded from a pentagon.

**Why not just invoke a \(C_5\)-homomorphism?** Take five classes of size 60, one special vertex in each, and the complete cyclic core minus the pentagon of five edges between successive special vertices. Add one satellite adjacent to all five special vertices and nothing else. This is triangle-free, with \(a=60,\Delta=1,s=1\), but it is not \(C_5\)-homomorphic. A core transversal of nonspecial vertices is a pentagon; any homomorphism to \(C_5\) maps this cycle by an automorphism (a closed walk of five \(\pm1\) steps around the cycle must take all steps with the same sign). All remaining core vertices have two neighbors in their prescribed adjacent transversal classes, so their types are forced; the satellite cannot touch all five types. The example works for any equal class size at least 52; the theorem uses no divisibility constraint. For the catalog’s exact \(N\) divisible by 5 one can add four isolated vertices and use class size 112, since \(15\cdot5+37=112\).

This connects back to the repository's Moore-graph pentagon layers: a common-neighbor condition certifies compatibility of most contacts, while the exceptional assignments are charged against an exact missing-edge budget. Near the balanced core, the five-cut mix preserves the sharp \(1/25\), rather than introducing an additive \(o(N^2)\) error.

`node replay.js` checks the constructed non-homomorphic witnesses at class sizes 52, 60 and 112, including the divisible-by-five case.
