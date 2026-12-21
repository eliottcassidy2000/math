# Exact noisy budgets when both face and anchor reads can fail

Extend [Hadamard's integral face and anchor classification](https://github.com/eliottcassidy2000/math/commit/c9978dcf3ec31dd90e11ff3316ee4cec75c0c0c8) and [Euler's erasure budget with the face data trusted](https://github.com/eliottcassidy2000/math/commit/3fc89abf0af5a40d9e9a54340e5232e1af3e597a). Here the physical bank consists of eight individual cube vertex values and the six signed face differences. Any distinct chosen measurement, including a face, can be lost or misreported. No other linear combinations or rereads are allowed.

For e silent wrong values and r known erasures, write q=2e+r+1. Exact minimum fixed budget:
```
required distance q         1   2   3   4   ≥5
over Q / valid integer data 8   9  13  14   impossible
over fields of odd char     8   9  13  14   impossible
over F₂                     8  10  13  14   impossible
```
The gap at one erasure is the joint analogue of the parity-tetrahedron seam. Over the integers, recovering from a determinant-2 minor here means unique exact decoding of valid integer reports, not an integral-linear inverse on arbitrary reports.

## Distance-three and distance-four bounds without a search

Use vertex coordinates f(x) and on each face the signed alternating combination of its four vertices. The full bank has distance four. If at least four vertices differ this is immediate. A change at one vertex hits its three incident faces. Two changed vertices have at most two common faces, so at least two faces see exactly one of them. For three changed vertices, vanishing of all face differences would make f affine; a nonzero affine function on a binary cube has at least four nonzero values over any field (pair along a nonzero coefficient, or it is constant). A single changed vertex attains weight four.

Every *pair of physical reads* can both belong to some weight-four word:
- Two vertices: if they share a coordinate value, use the affine indicator of that face. For antipodes, use an affine function supported on the four vertices where two selected coordinates agree, or where they disagree, whichever contains the antipodes.
- Two intersecting faces: change one vertex of their intersection. For opposite faces, use a pair of adjacent vertices on the edge normal to those faces, with both changed by the same amount. The two shared faces cancel.
- A vertex and a face containing it: change that vertex alone. Otherwise use the same adjacent-pair change along the normal starting at that vertex.

Thus omitting any two reads destroys distance three. With one omitted read the original distance-four bound loses at most one. Every individual read belongs to a weight-four word, so no proper subbank has distance four. The usual distance criterion then gives the exact mixed-fault budget.

## One erasure, with face data also at risk

The lower bound nine is dimension. Label vertices by integers 0,…,7 in binary, then face reads 8,…,13 by (coordinate 0 lower, coordinate 0 upper, coordinate 1 lower, and so on). The nine reads
```
1,2,4,6,7,8,9,10,12
```
give determinants −1,−1,1,2,1,−2,−1,1,−1 after deleting one read in the indicated order. Each is invertible over Q and every odd-characteristic field. A direct check uses row e_v for a vertex and ±1 on the four places of a face, sign (−1) to the sum of its two free bits.

Over F₂, a nine-read distance-two bank would be a full circuit, so its nine rows would sum to zero and no proper subcollection would. At least four reads must be vertices, because the face rows kill the four-dimensional affine subspace. The sum of any set of face rows is an affine indicator in the vertex-coordinate dual space over F₂, hence has weight 0,4 or 8. Thus the number of vertex rows in a nine-read circuit can only be 4 or 8. Eight vertex rows cannot cancel one face. With four vertex rows and five faces the face sum is the face opposite the omitted face (all six faces sum to the all-ones vector). That opposite face is itself present, creating a proper five-row dependence with the four vertices, a contradiction. Ten suffice: take all eight vertices and an opposite pair of faces. A lost face leaves all vertices; a lost vertex lies on exactly one of the two faces, and the other three terms on that face recover it. Clean recovery needs just the eight vertices.

This encodes the known eight-plane coefficients under the numerical face model. It does not recover an unknown residue class or supply a complementary Gysin image.
