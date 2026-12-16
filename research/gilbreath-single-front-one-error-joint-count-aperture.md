# Minimum-count interval banks have a sharp one-error aperture

The [single-front interval theorem](https://github.com/eliottcassidy2000/math/blob/284e3660e41b50925f3fa83aca3d8e5514fa5477/research/gilbreath-single-front-interval-budgets-all-fault-levels.md) gives two separate optima: one wrong report needs ceil(3N/2) total intervals on N=n+1 prefix vertices, and allowing more intervals can make the longest interval length 3. What if the bank must also attain the minimum *count*? The exact smallest maximum length is
```
3 : N=4,5
4 : N=6,7,9,11
5 : all remaining N≥4.
```
For eight spend bits (N=9), this means **14 total reports with longest interval 4**, not 3. These are independently reported interval checks, not parities assembled from reused noisy cells.

## Lower bounds from the first few prefix cuts

All graph degrees equal 3 for even N; for odd N just one vertex has degree 4, the surplus vertex. In either case, subtract the mandatory path edges; the remaining chords have one stub per ordinary interior vertex and two per ordinary endpoint.

If maximum length is 3, an ordinary endpoint 0 uses chords 02 and 03. Unless the surplus lies in the first four vertices, only vertex 1 can offer another chord out of that prefix; the prefix cut then has at most two edges including the path. This rules out length 3 for even N≥6, and for odd N≥9 because the argument at the other end requires the same surplus to lie in the last four vertices. For N=7 the two requirements place the surplus at vertex 3. Endpoint 6 uses chords 63 and 64, and the two chords incident at 3 use its entire chord allowance. The only left candidate for a second chord crossing the first-four cut, 14, is blocked by the already occupied vertex 4. Thus N=7 also needs length 4. If an endpoint itself is surplus, length 3 is impossible from its degree alone.

If maximum length is 4 and the first six vertices are ordinary, the cut after vertex 3 needs at least three chords. In fact the first four vertices have five chord stubs total, so the number crossing is odd and cannot be one. Edge 04 is forced (otherwise 02 and 03 spend four stubs internally), together with either 02 or 03. The two other available stubs in the first four positions must both leave the prefix. In particular vertex 1 has to use 15, since 4 is already saturated by 04. Now the first six vertices contain at least three internal chords: 04, the other chord from 0, and 15. Of their seven chord stubs at most one crosses the first-six cut, a contradiction whenever N>6 and the first six vertices are ordinary. For even N≥8 this rules out length 4. For odd N≥13 it would force the unique surplus into both the first and last six vertices, which cannot happen.

## Banks attaining the bounds

For N=4 use K₄. At N=5 use chords (02,03,14,24), in addition to the path. Their terminal vertices have neighbors at distances 1,2,3. To extend a bank by two sites, replace the terminal vertex by a triangle at the final three sites. Its three old incident edges attach one to each triangle vertex: the old path edge attaches to the first, the longest of the remaining two old edges attaches to the second, the shorter to the third. The terminal again has neighbors at distances 1,2, and at most 4. Inductively the new edges have length at most 5, and at the first extension from N=4 at most 4.

Triangle expansion preserves edge connectivity at least 3. Cuts not splitting the triangle inherit the old cut; cuts splitting it contain two triangle edges and at least one further edge. For the latter assertion, if no further edge crossed, the old graph with the former terminal deleted would partition its remaining vertices into two pieces each containing a neighbor of that terminal. The piece containing only one neighbor would have had an original cut of size one, impossible. Degrees and the edge count remain optimal after expansion.

For the remaining length-four exceptions the following chord banks suffice, with the path always included:
```
N=7:  02 03 15 26 46
N=9:  02 03 15 37 48 68
N=11: 0–2 0–4 1–5 3–7 5–9 6–10 8–10
```
For a short finite replay, take each listed bank, loop over nonempty subsets of vertices 0 through N−2, and count edges with exactly one endpoint in the subset; the minimum is 3 in each case. The [cap model](https://github.com/eliottcassidy2000/math/blob/c0a54c9143ab892ca6acc9dab6604249bfec17b5/research/gilbreath-two-color-handoff-sharp-interval-syndrome.md) identifies this cut distance with the one-error handoff requirement. None of the proof assumes prime realizability of the stencil.
