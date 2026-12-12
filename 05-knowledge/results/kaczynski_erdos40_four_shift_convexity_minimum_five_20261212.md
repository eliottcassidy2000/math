# Five shifts is the first possible nonconvex overlap bank at cap 4 or 5

2026-12-12. **Computer-assisted exact theorem.** For every bank of
four distinct positive integer shifts, at ordered sum cap 4 or 5,
the region of limiting retention vectors is convex. In fact
there is one compatible tile bank that supplies **every**
possible connected-tile profile. With [Gauss's five-shift construction](https://github.com/eliottcassidy2000/math/commit/1a686604f9fcfc1cbcea52f0203d49caf958400c),
five is the exact minimum for nonconvexity. No density hypothesis
is used and this does not solve Erdős #40.

## 1. Local atlas and signed differences

The [rooted atlas theorem](kaczynski_erdos40_rooted_tile_limit_complete_classification_20261212.md)
reduces to finite Sidon tiles: at cap 4 or 5 the internal cap is 2.
Split a tile into components for the measured positive shifts.
Each shift appears at most once in a Sidon tile. Thus a connected
component uses at most four edges and has at most five vertices.
Its profile records, for each coordinate, \(1/b\) if its label
appears and zero otherwise, where \(b\) is its size. A bank
of tiles is compatible exactly when no two of its types contain
oppositely oriented translates of a common three-point shape:
a cross-peak of at least 3 is exactly a reflected match of
three points. Any tile of size at most two is automatically
compatible.

A connected tile has a spanning tree using each shift label
at most once. On an abstract tree, fix one root coordinate
to zero and use the four signed labels for its edges. The
difference between any two sites is the signed sum along
their simple tree path, with each coefficient in \([-1,1]\).
Consequently the following tests depend only on which of
the forms \(\sum_{i=1}^4 c_it_i\), \(|c_i|\le2\), vanish:
* two represented sites coincide;
* two distinct unordered site pairs have equal absolute gap,
  or a gap equals a measured shift;
* across two connected tiles, a reflected triple matches,
  checked by equality of two signed differences.

Thus the entire set of connected profile types, and the graph
of compatible representatives, depend only on this finite
**zero signature**, not on the sizes or relative ordering
of any other combinations. Sorting the shifts is just a
coordinate relabelling.

## 2. Every signature has a representative below 129

Given \(0<t_1<t_2<t_3<t_4\), take every form with coefficients
in \([-2,2]\). For a form zero on \(t\), impose \(c\cdot x=0\).
For a form positive on \(t\), impose \(c\cdot x\ge1\);
its negative already handles the opposite side. The resulting
polyhedron contains \(t\), has \(x_1\ge1\) and
\(x_{i+1}-x_i\ge1\), and admits a vertex minimizing
\(x_1+\cdots+x_4\): the minimum is achieved on a compact
nonempty face, whose extreme points are vertices.
At the vertex choose four linearly independent tight rows
and form an integral matrix \(D\) with entries in \([-2,2]\).
The right-hand column has only zeros and ones. By Cramer's rule,
multiplying the vertex by \(|\det D|\) gives a strictly
increasing positive integer bank with the same zero signature.
Each coordinate is the absolute determinant of a matrix whose
four column norms are at most \(2,4,4,4\), so it is at most 128.

## 3. Exact replay

[Replay script](../../04-computation/kaczynski_erdos40_four_shift_convexity_20261212.js)
enumerates all \(\binom{128}{4}=10{,}668{,}000\) sorted banks,
retaining one representative for every distinct zero signature.
It computes signatures by grouping the first two terms of a
form by their sum and looking up the negative of the last two
terms. It retains one of \(c,-c\) by the sign of its first
nonzero entry. There are **2,340** signatures.

For each representative, start from \(\{0\}\) and grow all
normalized Sidon tiles by adding a vertex at a measured shift
from one of the current vertices. Every connected tile is
obtained this way from a rooted traversal of a spanning tree,
and intermediate subsets remain Sidon. Stop at size five.
Group the tiles by shared profile. For every pair of candidate
tiles compare the ordered gaps of their increasing triples;
reversal detects an incompatible reflected triple. The script
uses exact constraint search: choose a representative of a
smallest remaining profile group, delete incompatible choices,
and recur. No unknown or negative outcomes were returned. The
largest search visited only 13 internal choice nodes. Tiles of
size at most two need no search and may all be included.

Hence all connected profiles occur together in a compatible
bank in all 2,340 signature types. By finite-bank realization,
their convex hull is the actual limiting profile region in
each case, not just an outer bound. Banks with fewer than four
shifts inherit convexity by completing them to four and
projecting: along any subsequence realizing a smaller-bank
vector one can pass to a subsequence where the added
coordinates converge too.

Expected replay output:
\[
  (\text{numeric banks},\text{relation types},\text{successful types},
    \text{largest choice search})=
  (10668000,2340,2340,13).
\]
