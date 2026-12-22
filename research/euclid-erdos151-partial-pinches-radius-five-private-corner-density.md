# Partial pinches: square radius three and private-corner density 3/125

In the established reduced K4-free maximum-degree-nine counterexample geometry, let H be a simple triangle-free graph of triangular modules, max degree at most three. Let B be its noncubic modules, P=sum over B of (3-deg v), and E_r the edges both endpoints of which have distance ≥r from B. The fully pinched case is excluded by [the combined local proof](https://github.com/eliottcassidy2000/math/blob/85c41ed6f970f3e46fca708990d0b9e87aba9fc1/research/hardy-erdos151-fully-pinched-cubic-component-closure-synthesis.md).

**Theorem.** Every square has a vertex at distance at most two from B. E_5 is empty, so all module vertices lie within five steps of B, and N≤floor(125P/3). This is a necessary condition in the partial-pinch reduction, not a proof of Erdős #151.

## Local square closure survives the private exterior
The square-union closure after the unconditional four-square ladder veto has ten shapes. The maximum distance of a vertex to a specified initial square (max over all choices of that square and all vertices) is listed below. I independently generated these shapes by exact graph canonicalization within degree classes, attaching every possible additional square along an edge and rejecting triangles, degree>3 or a four-square ladder. BFS from the four vertices of each square gives:
 
| vertices, edges, squares | maximum distance | collars | sewing choices |
|---|---:|---:|---:|
| 4,4,1 | 0 | 4 | 2304 |
| 5,6,3 | 1 | 7 | 9728 |
| 6,7,2 | 1 | 21 | 180224 |
| 6,8,5 | 1 | 3 | 4096 |
| 7,9,3 | 1 | 7 | 77824 |
| 6,9,9 | 1 | 1 | 512 |
| 8,10,3 | 2 | 32 | 1622016 |
| 8,11,4 | 2 | 3 | 32768 |
| 8,12,6 | 1 | 1 | 4096 |
| 8,12,4 | 1 | 1 | 4096 |
 
The [four-square ladder veto](https://github.com/eliottcassidy2000/math/commit/d33078dbbf23829d8cdd97329598d4ca510fe417) uses only marked actual pinches and tests sites whose two endpoints are internal cubic module vertices. Private end ports cause no change: represent each private corner by its own leaf edge. The end rung and rail seams remain actual pinches, with their actual and opposite matchings, and no matching on any unmarked stub is used.
 
If a square lies at distance≥3 from B, grow its square cluster. Either it contains a forbidden ladder or the ten-type closure must terminate. All core vertices of a completed cluster are then at distance≥1 and hence cubic. The induced one-neighbor collar used in the ten-type proof allows all chords between core ports, all partitions of other outside neighbors, all edges among those outside neighbors. If an outside module is not cubic, complete its three named corner sites with distinct private-leaf stubs. All actual marked seams still have their matching; no matching is required on a private stub. All core sites have both module endpoints cubic, and every known high neighbor and every known ordinary low label at such sites remains exact. The forced high adjacency within a triangle, actual matching closure and named return remain actual physical edges even if an exterior terminal is private. Additional exterior high edges can only strengthen a K4/page obstruction. Thus the same collar compiler applies. Its capacity/K4/page survivor triples using only core capacity and retaining stub terminals (my independent audit) are 2/2/0, 58/34/0, 9/3/0, 120/12/0, 0/0/0, 512/2/2, 0/0/0, 0/0/0, 10/4/0, 8/3/0. For K3,3 both final sewing charts force six distinct neighbors at each site (four high, two known low); every low has three already forced common neighbors. Its distinct extra center would add a fourth. This is the original saturated-edge veto, independent of anything beyond the component. No core survives. This proves the square radius three statement. The corrected singleton requires no stronger active-pentagon premise; the [stub-terminal proof](https://github.com/eliottcassidy2000/math/blob/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a/research/shannon-erdos151-singleton-square-exterior-stub-closure.md) is sufficient.
 
## Eight incident returns force a local Petersen patch
Use [Riemann's sitewise saturation insight](https://app.slack.com/archives/C0CR5PHT4LR/p1797964147515849) and [Gauss's open Petersen-minus-edge capacity veto](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae). Fix i in E5. Both forward and inverse actual/opposite routes exist, giving precisely four outgoing and four incoming directed returns. Their middle seams are actual pinches. Terminals may be private corner leaf-edges.
 
The usual square-free endpoint-slot argument applies locally:
* If two length-two connecting paths share their terminal endpoints, their square has one endpoint of i at depth≥5, intermediates at depth≥4 and the reached endpoint at depth≥3. This is impossible by the preceding square-radius statement. A path cannot be used in both directions, since actual and opposite matchings differ.
* If a terminal pair has a known low connector, one terminal endpoint is adjacent to an endpoint of i, at depth≥4, hence the other terminal endpoint is at depth≥3 (or a private leaf at a boundary vertex, impossible at such a depth). Any square or triangle in the standard opposite-endpoint argument therefore lies at depth≥3 or is globally a triangle. Only the opposite-opposite pair can be used, at most once.
* A high-face return would produce a square, all of whose vertices have depth≥3. There are four distinct ordinary low labels at i and one extra center, because any duplicate low label gives a square through i.
 
Thus the eight returns incident to i must fill four low slots plus four extra slots. A private leaf cannot realize all four extra slots. Both endpoints of the extra partner x are real modules connected by two-edge paths to endpoints of i. The [four-path subdivision and diagonal attachment argument](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/research/kaczynski-erdos151-square-free-fully-pinched-core-impossible.md) uses only the endpoints of these terminal edges, their four common intermediates, the two diagonal attachment vertices and connectors from the saturated hubs. All these vertices are within distance two of an endpoint of i, at depth≥3. The triangle and square tests in the argument apply, so the patch is Petersen minus its final edge or closed Petersen. Gauss's zero-capacity replay excludes both patches. Consequently E5=empty.
 
## Count actual boundary layers
Put L=sum_{v∈B} deg(v) and n_j=count of modules at distance j from B. E5 empty implies n_j=0 for j≥6, and layer five is independent and cubic. Every vertex at depth one or more is cubic and has at least one previous-layer neighbor, so n1≤L and n_{j+1}≤2n_j. The last layer has all three incident edges entering layer four, so 3n5≤2n4≤16L. Therefore
 
N≤|B|+(1+2+4+8+16/3)L≤P+(61/3)2P=125P/3.
 
By comparison, Riemann's square-free E2 cutoff yields 13P/3. The mixed proof gives uniform depth, not just a tail estimate. The unresolved task is construct a selector from the named partial-boundary slots, including nonsurface four-page edges.
 
## Archive mechanisms
- [Rooted comparison distance](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): a chosen root retains the true edge labels and their local distances.
- [Quadratic support for fault-tolerant reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e): count all actual incident reads, not merely the forward half of the transcript.
- [Mod-three sign-free square query boundary](https://github.com/eliottcassidy2000/math/commit/152da975103be2697f046d7608cfe7be0a319a34): use exact occupied-slot rank to turn a loose budget into a pointwise exceptional geometry.
 
These are shared proof mechanisms, not equivalences between the underlying mathematical objects.
