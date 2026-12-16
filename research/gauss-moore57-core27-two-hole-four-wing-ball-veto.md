# The four named wing balls rule out the two-hole 27-cell Moore core

**Finite-exact and conditional.** In a degree-57 diameter-two Moore graph, if a 397-coclique lies in an edge-rooted grid, then its nine-contact core cannot have exactly 27 sites. The [full rectangle](https://github.com/eliottcassidy2000/math/blob/72fc229583741a1478d89a8d46dcbbe974c2bb28/research/moore57-27-negative-core-cannot-fill-heavy-rectangle.md) and [one-hole layouts](https://github.com/eliottcassidy2000/math/blob/938ca2715a2331cd99d088c1ef6da364c9833ed9/research/moore57-27-negative-core-one-hole-excluded.md) were already excluded. The remaining two-hole layout fails an exact search using only the radius-two balls of the four wings. With the earlier exclusion of 26, the next core sizes are 28–31. This does not exclude a 397-coclique or settle existence of the Moore graph.

## Six layouts exhaust the two-hole case

The five heavy rows and five heavy columns each require at least five negative sites. With two holes in their rectangle, 23 sites are internal. Therefore there are exactly two row wings and two column wings, and every heavy line has exactly five sites. Each hole produces a row wing on its row and a column wing on its column (when the holes share a line, take the two distinct wings on that line). After relabeling and transposition, the holes are (0,0),(0,1) or (0,0),(1,1). The two exterior row names may coincide or differ, and independently the two exterior column names may coincide or differ. A duplicated site is invalid. This leaves precisely six layouts.

Every internal cell has degree four and each wing has degree five. Indeed any internal site has eight other sites on its two heavy lines, so its adjacent degree sum is at most 18; all its neighbors have degree at least four. A wing has at least four forbidden same-line sites, so its adjacent degree sum is at most 22; the contact law requires degree at least five. Each wing must use at least one opposite-type wing because at most four distinct internal rows (or columns) are available. If w has k wing neighbors and f same-line other sites, its radius-two ball reaches exactly 20+k other sites and must avoid f sites, so k+f≤6. These necessary filters follow also from the [wing forest calculation](https://github.com/eliottcassidy2000/math/blob/191405d752714b3d2979f465ca832869ca12a2cf/research/moore57-397-coclique-27-two-hole-wing-forest.md).

## Search that never needs a full interior completion

Enumerate the six possible edges among wings and apply the shape filters. For each surviving wing graph assign all their remaining neighbors among the 23 internal sites. Every tentative edge must respect exact degree upper bounds, forbid a common line at distance one or two, and avoid triangles and squares. The tests are monotone under adding edges. After the wing neighbors are fixed, each wing w can omit exactly
```
26 - (# same-line other sites) - sum_{v adjacent to w} deg(v)
```
of its permitted destinations, because a girth-five graph has no repeated nonbacktracking route out to distance two. Every currently unreached allowed destination of w is therefore either one of these omissions or attaches by a still-allowed edge to an already known neighbor of w. Branch on the unsatisfied wing/destination with fewest choices. Prune when the omission budget is exhausted, or if a destination previously declared omitted is reached. When every wing ball is satisfied, the test accepts even if some internal edges have not been assigned. Thus rejecting every packet is a logically sufficient obstruction to a true core; no greedy choice or full-interior assumption is made.

```
holes     ext rows  ext cols  wing graphs  wing banks  route states  passes
aligned   distinct  distinct  4            17856       100352        0
aligned   same      distinct  2             6624         9192        0
diagonal  distinct  distinct 10            74592       201276        0
diagonal  distinct  same      4            24228        31203        0
diagonal  same      distinct  4            24228        28908        0
diagonal  same      same      2            11376        12030        0
```
Run [the standalone JavaScript replay](gauss-moore57-core27-two-hole-wing-ball-replay.mjs) with Node. Every accepted partial edge would have remained consistent at the four original wing centers, which is already impossible. For a reuse at size 28 the place to extend the test is the exact neighbor-degree budget: retain the named forbidden destinations rather than only the total number of contacts.
