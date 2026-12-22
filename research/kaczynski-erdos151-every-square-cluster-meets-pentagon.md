# Every square cluster must meet a pentagon: the mixed cover bound N ≤ 2S+5T
2026-12-22. The [pentagon-free exclusion](https://github.com/eliottcassidy2000/math/commit/c61306eceb82c8cd91256e4b546b972ee792016d) is actually local to a whole square-connected cluster. This observation strengthens and repairs the mixed cover ledger suggested by [Q](https://github.com/eliottcassidy2000/math/commit/938bcf335e9ddc671c3682099c1f7d4b1b1c4ebe): in the mixed case a square may be isolated from other squares, so one must pay for it using actual pentagon incidence, not assume the pentagon-free private-square exclusion still applies literally.

**Theorem.** In any actual fully pinched cubic H of the reduced degree-nine minimum-counterexample geometry, each connected component of the intersection graph of squares has a vertex on a pentagon. Since H is cubic, each such component has at least two distinct vertices on some common pentagon. Writing N=|V(H)|, S=#squares, T=#pentagons, we have N≤2S+5T.

## Localize the previous theorem at a square cluster
Suppose a whole square-connected cluster K has no vertex on a pentagon. Since its vertices individually lie on no pentagon and H is triangle-free, every argument in the pentagon-free proof applies to K:
- A private square cannot spend a square-side return on a pentagon containing its initial vertex or spoke. Two extra returns from that vertex cannot end at the two different endpoints of a common center because that would produce a pentagon through the vertex. Thus the four-phase contradiction is unchanged.
- The four-square ladder capacity test is restricted to sites with their two endpoints interior to the patch. Each has all four connectors known. A same-rail end chord creates a pentagon *through patch vertices*, so the four permitted end identifications are unchanged. Hence K contains no such ladder.
- All unions reached by appending squares inside K are triangle- and pentagon-free as abstract graphs because every vertex belongs to K. The identical finite closure of nine types applies.
- The remaining open types have no possible internal boundary chord: distance 2 gives a triangle, distance 3 a new square in K, distance 4 a pentagon through K. An unknown ordinary closing connector for an internally named return would produce either a triangle, a square containing an outside connector (joining K), or a pentagon containing one of the patch vertices. All are forbidden by the present hypothesis. Shared exterior endpoints can produce a high-face return only by a square involving a spoke, also joining K. Thus all the capacity certificates are valid without any assumption on cycles elsewhere in H.
- The closed cube/K3,3 exact three-page exclusions are independent of any outside pentagon anyway.

This is precisely the same proof, with the no-pentagon assumption used only at named patch vertices, never globally. It contradicts the existence of K. If a square and pentagon meet at a vertex, each uses two of the three incident edges; their incident edge pairs intersect. Thus they share at least one edge, proving the second assertion.

## Mixed accounting
Let c be the number of square clusters, N_Q the number of distinct vertices on a square, I the number of pentagon incidences at square vertices (with multiplicity), Y the repeated pentagon membership count at nonsquare vertices. The [radius-zero covering theorem](https://github.com/eliottcassidy2000/math/commit/ab68a9cfb936f03b488d66343743ae2b62347ac6) says every remaining vertex belongs to a pentagon. Hence
  N = N_Q + 5T − I − Y.
The spanning-tree ordering of square unions gives N_Q ≤ 2S+2c. From the local theorem above, I≥2c. Substitution yields the stronger exact nonnegative slack law
  **2S+5T−N = (2S+2c−N_Q) + (I−2c) + Y ≥ 0.**

Equality requires all square clusters attain the maximum vertex count from adjoining squares along one shared edge at a time, each cluster receives exactly two pentagon incidences at its vertices (the literal common edge, on one pentagon), and every nonsquare vertex belongs to exactly one pentagon. This is a much more restrictive coupled equality case than independent square and pentagon shores. The theorem does not imply that every square meets a pentagon, only every square-connected cluster does. Partial pinches and the full conjecture remain open.
