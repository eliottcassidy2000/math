# Six pentagons do not detect the independent square checks

This extends the [marked Mac Lane calculation](README.md) to five inputs. It is the associahedral counterpart of the repository's [marked-tail cycle ledger](https://github.com/eliottcassidy2000/math/commit/150848bce2f1e9572524e6409471d9d3596c8834), on a different polytope.

The associahedron for five ordered inputs is the flip complex of triangulations of a labelled hexagon. It has 14 vertices and 21 edges; fixing one of six short diagonals gives a pentagonal face (triangle + pentagon), and fixing one of three long diagonals gives a square face (quadrilateral + quadrilateral). In the square, the two flips act on disjoint subpolygons. This is why a natural transformation on actual framed transfers supplies the square automatically: the two independent changes leave each other’s data alone. It is not a second copy of the associator pentagon.

## Exact gauge budget

Give each flip an arbitrary sign in \(\{\pm1\}\), interpreted symmetrically across an unoriented edge. Flipping the sign choice of a vertex frame changes the signs on its incident edges. The only observable signs after these frame changes are face holonomies. To see completeness, the pentagons and squares tile a sphere; any closed edge walk modulo two is a sum of facial boundaries. The product of all nine face holonomies is \(+1\) since every edge occurs twice. Conversely any set of even total face defects is attained: select paths in the connected dual graph pairing the defective faces, and put a minus on each primal edge crossed an odd number of times. Thus there are eight independent sign tests.

After all six pentagons pass, there are **two independent square tests left**. Neither the face counts nor requiring the pentagons alone supplies the disjoint-operation compatibility. This does not qualify Mac Lane's theorem: its associator is natural and obeys the functor laws to begin with. The counterexample concerns arbitrary chart transitions after forgetting those hypotheses.

## A reflection-symmetric invisible defect

Use vertices \(0,\ldots,5\), with reflection \(i\mapsto5-i\). It swaps all short diagonals in pairs, swaps the square faces labelled by \(03\) and \(25\), and fixes square \(14\). For reflection-invariant signs with all pentagons flat, the two exchanged squares have equal signs and \(14\) must be positive by the product rule. Both possibilities occur: the all-positive assignment is one, and the other puts a minus on just the three edges of the path
~~~
{02,03,04} -> {02,03,35} -> {02,25,35} -> {15,25,35}.
~~~
Reflection swaps the outer two edges and fixes the middle edge. The first edge touches square \(03\) and pentagon \(02\); the middle edge touches pentagons \(02,35\); the third touches pentagon \(35\) and square \(25\). So each pentagon is positive, \(03,25\) are negative, and \(14\) is positive. This is a fully explicit obstruction that neither the unsigned comparison graph nor the six pentagons will read.

Together with the four-input \(1+2+2\) reflection, this explains what changes from four to five inputs: at four there is the associator's single pentagon; at five there are both overlapping regroupings and truly separate changes. The coincidence “six pentagons / six functors / six tournament vertices” is not an identity among their roles. The practical lesson for the earlier shtuka charts is to test disjoint base-change squares in addition to prime-by-prime or reassociation coherence.
