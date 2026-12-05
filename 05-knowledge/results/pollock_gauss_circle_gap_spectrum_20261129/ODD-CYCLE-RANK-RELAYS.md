# The odd-polygon tree and the rank 6 / rank 18 cycle relays

This separates three coordinates that can otherwise get confused: polygon length, physical dimension, and integral lattice rank. The [hinge wheel](MEDIAN-HINGES-WHEEL.md) supplies three translation sheets, and the [Platonic lattice chart](PLATONIC-MITTENPUNKT.md) supplies one six-dimensional icosahedral lift. The simultaneous 5 and 7 relay uses a **different** lattice.

## 1. The planar axis is real, not a zero state

Write an odd number as \(n=2j+1\). Sending the base-three index \(j\) to \(3j,3j+1,3j+2\) makes the packet
\[
n\longmapsto(3n-2,3n,3n+2).
\]
The root 1 is an address, not a nondegenerate regular polygon; remove its self-child. Every other positive odd label has a unique parent given by deleting the last ternary index digit. The two interior midpoints of the packet are \(3n-1,3n+1\). The midpoint between the rightmost entry and the next packet's leftmost entry is \(3n+3\). As \(n=1,3,5,\ldots\), these give \(2,4,6;\ 8,10,12;\ldots\), every positive even exactly once. Thus an even has a canonical type: interior-left, interior-right, or between packets. At the root the rightmost child is the Fermat prime 5 (3 is Fermat as well). Iterating the middle child on 5 and 7 gives \(5\cdot3^j\) and \(7\cdot3^j\).

The actual cycles \(C_{2r+1}\), \(r\ge1\), are planar and are precisely the degree-two Moore cycles: diameter \(r\), order \(2r+1\). \(C_{2r}\) has diameter \(r\) and order \(2r\), so misses the Moore bound by one. This is one rigorous reason to place the odd-cycle axis at 2 rather than 0. It does not require a lattice to carry every rotation. For a rank-two lattice a rotation has integral trace \(2\cos(2\pi/m)\), so the only possible orders are 1,2,3,4,6. The planar pentagon exists but its fivefold symmetry cannot preserve a planar lattice.

## 2. The dimension-three five and the Petersen quotient

There are five convex Platonic types: their face and vertex parameters \((p,q)\) obey \(1/p+1/q>1/2\), whose solutions with \(p,q\ge3\) are \((3,3),(3,4),(4,3),(3,5),(5,3)\). In this precise sense 5 is also the largest face length or vertex valence of any Platonic solid.

There is a literal Petersen handoff, not an equality between the five solids and one graph. Identify opposite vertices of the dodecahedron and its pentagonal faces pass to six projective faces; the resulting skeleton is the Petersen graph. [The antipodal double cover is documented here.](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4C6C74E71345E1C2C1048853BF638F4D/S0004972700025053a.pdf/double_covers_of_graphs.pdf#page=1) Explicitly the dodecahedral graph is \(G(10,2)\) with outer step 1 and inner step 2; opposite vertices have indices shifted by 5. Reducing the two rails mod 5 gives \(G(5,2)\), the Petersen pentagon/pentagram. This is a degree-three graph; it is not a rank-three crystallographic realization of the fivefold rotation.

## 3. Two six-dimensional lattices do different jobs

**Golden icosahedral lift.** The ordinary three-dimensional icosahedral representation has irrational trace at order 5. Any rational representation containing it also contains its Galois-conjugate three-dimensional representation; both together force rank at least six. The [six-dimensional crystallographic construction](https://journals.iucr.org/a/issues/2014/05/00/eo5032/index.html) attains it. Rank 4 can support a lone order-five operator via \(\Phi_5\), and rank 5 is not forbidden in general. The condition producing the 4/5 skip is specifically *retaining the physical 3-dimensional action*.

For the particular Minkowski lattice of the previous chart there is a useful new obstruction: **no Euclidean lattice isometry has exact order 7**. In coefficient coordinates \(a_i+b_i\varphi\), the golden-conjugate squared norm is \(\sum_i(2a_i^2+2a_i b_i+3b_i^2)\). Its parity conditions pair every \(b_i\) with an \(a\) in a different cyclic coordinate. If all \(b_i=0\), a nonzero vector has norm at least 8. If all \(b_i\) are even with one nonzero, the norm is at least 10. If two are odd the norm is at least 6. For one odd \(b_i=\pm1\) the minimum is 5, achieved by \(a_i=0\), the forced odd \(a\) in the other coordinate \(\pm1\), and other entries zero. Thus there are exactly twelve shortest vectors, the lifted icosahedron vertices. A nonidentity rational operator of prime order 7 in rank six has characteristic polynomial \(\Phi_7\) and fixes no nonzero vector. It would partition the twelve shortest vectors into seven-cycles. This is impossible. This test uses the lattice metric; it is not a claim about arbitrary integer changes of basis.

**Seven-slot augmentation lattice.** Use instead
\[
A_6=\{(x_1,\ldots,x_7)\in\mathbb Z^7:\textstyle\sum x_i=0\},
\]
with its usual Euclidean metric. It has rank six and 42 shortest vectors \(e_i-e_j\), so is not the golden lattice just discussed. A cyclic permutation of all seven slots acts with characteristic polynomial \(\Phi_7\); a 5-cycle fixing the remaining two slots acts with characteristic polynomial \((X-1)^2\Phi_5\). Hence \(A_6\) supports both rails as different isometries. They cannot be commuting independent order-5 and order-7 operators in rank six: their product would have order 35, which needs at least ten rational dimensions (either a primitive 35-component of degree 24 or distinct components of degrees 4 and 6). The slot count \(7=5+1+1\) is fixed throughout this comparison; it does not identify either group with the physical rotations of the Platonic solid.

## 4. A precise ternary rule forces 6,18,54,… and preserves earlier periods

For \(s=3^j\) take \(A_6^{\oplus s}\). Shift the sheets cyclically, applying the chosen slot permutation \(w\) only on wrapping from the last sheet to the first:
\[
(v_0,\ldots,v_{s-1})\longmapsto(wv_{s-1},v_0,\ldots,v_{s-2}).
\]
A marked slot returns only after \(s\) steps per turn of the base cycle. The seven permutation slots in each sheet thus give either one \(7s\)-cycle or a \(5s\)-cycle and two \(s\)-cycles. This proves a literal six-dimensional pair \((7,5)\), and a rank-eighteen pair \((21,15)\) with \(21=15+3+3\) in the padded rail. The next prediction in this model is rank 54 with \((63,45)\).

There is a stronger reason for rank 18 than simply having a period-21 permutation. The wrap operator has characteristic polynomial \(\det(X^s I-w)\) on the sum-zero sheet coordinates. On the 7 rail this is
\[
\Phi_7(X^s)=\prod_{i=0}^j\Phi_{7\cdot3^i}(X).
\]
For \(s=3\), it has **both** primitive order-7 and order-21 modes, of respective ranks 6 and 12. The 18 is forced by preserving those independent spectral components in one rational linear operator. At the next stage it keeps those and adds the primitive order-63 mode of rank 36. In general their minimum total rank is \(6\cdot3^j\). The 5 rail has \((X^s-1)^2\prod_{i=0}^j\Phi_{5\cdot3^i}(X)\), so in rank 18 its nonpadding primitive orders are 5 and 15, of ranks 4 and 8, and the padding has rank 6.

These are **minimal ranks for this cumulative specification**, not global forbidden dimensions. One can add fixed directions to a realization; a lone order-21 operator already exists in rank eight by adjoining primitive 7 and primitive 3 blocks, but has no primitive order-21 eigenvalue. A primitive order-21 eigenvalue alone needs rank 12. This is like the need to distinguish a period label from the specific object realizing it, but it is not a reduction to the rational quadratic periodic-point problem. The known missing rational periods 4 and 5 are results about a different family. [Flynn–Poonen–Schaefer's paper](https://people.maths.ox.ac.uk/flynn/arts/art11.pdf#page=1) gives the geometric version of that distinction.

**Hinge caveat and repair.** A single triangle hinge does provide three cyclic sheet addresses. But the full two-hinge lattice quotient is \((\mathbb Z/3)^2\), not \(\mathbb Z/9\); a cyclic return through all nine cannot be plain translation on that quotient. To implement the later cyclic relays geometrically with translation addresses, retain the first hinge line and refine just that one direction: if \(K\) is the original lattice and \(u=3A\) the primitive hinge vector in \(K\), then \(K+\mathbb Z(u/3^j)\) modulo \(K\) is cyclic of order \(3^j\). This is a directed refinement with a retained mark, not the unconstrained two-dimensional hinge.

## 5. An independent reason 18 and 57 meet

The abstract [57-cell](https://people.eecs.berkeley.edu/~sequin/PAPERS/2007_SIGGRAPH_57Cell.pdf#page=1) already has 57 hemi-dodecahedral cells, with a Petersen skeleton in every facet. It is an abstract rank-four polytope with 57 vertices and 171 edges, hence vertex degree six; it is not the proposed degree-57 Moore graph. Its [symmetry group is \(\mathrm{PSL}_2(19)\)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AA9994DA6BF77E302B7A3D6038FE60C2/S0008439500014958a.pdf/modular-reduction-in-abstract-polytopes.pdf#page=15), of order 3420. A vertex stabilizer has order \(3420/57=60\). Thus an order-19 element fixes no vertex, and the vertex action splits into exactly three 19-cycles. Removing the constant direction on **one** such cycle gives a rank-18 augmentation lattice, and the sum of all three is rank 54. These are precise dimension matches, but the 19-operator has characteristic polynomial \(\Phi_{19}\), not \(\Phi_7\Phi_{21}\); the polytope group has no element of order 7 because 7 does not divide 3420. The rails cannot be identified with this group action simply because their ranks coincide.
