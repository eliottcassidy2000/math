# A converse action on the connected Walsh torsion, from the cube to the 31 and 32 point sets

**PROVED with finite-exact input at five.** Let \(M\) be the
eight by eight normalized connected matrix from the
[Lyndon construction](tournament-lyndon-even-graph-primitives.md).
Use its **column cokernel** \(T=\mathbf Z^8/M\mathbf Z^8\).
There is a concrete marked isomorphism
\[
 T\simeq (\mathbf Z^8/\text{integer Haar rows})
                \oplus (D_3^*/D_3).
\]
The two indices are \(2^7\) and \(2^2\). The two factors come
from the 8-leaf binary tree and the two steps through the cubic
lattice from the face-centered lattice to the body-centered one.
The shared chessboard reading is the
[39-position prefix flag](../05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT-RANK-SEVEN.md).

There is more than an equality of orders. Tournament converse
induces an involution \(R\) on the connected cokernel. The split
above cannot respect converse as separate actions on the two
factors with the given projection. Instead there is a shear.
We exhibit a quarter-turn \(S^2=R\) on \(T\), and a nested pair
of maximal binary affine \(A_5\)-chains normalized by the induced
permutation of \(T/2T\) and its nonzero part. In particular
\[
\begin{array}{c|c|c}
 \text{coordinate labels}&\text{maximal chain length}
                  &\text{binary length of torsion subgroup}\\ \hline
 (T/2T)\setminus\{0\}&8&\log_2|T^R|=8\\
 T/2T&9&\log_2|T|=9
\end{array}
\]
The added coordinate is the zero label. The matching with
the eight pre-existing chain factors uses choices of frames.
No action of \(A_5\) on the torsion group is presumed.

## The five-name split and the three binary scales

Use zero-based tournament masks from the linked construction,
with \(p\) the singleton and \(t\) the directed triangle.
The ordered row labels and graph masks are
\[
 (ppt,pT_4,T_8,T_{10},T_{12},T_{40},T_{41},T_{76}),\qquad
 (58,15,29,62,63,126,221,495),
\]
where \(T_4\) here is the strong four-vertex mask 4.
Rows are primitive sums, with root zero in each least mask.
Each column uses the increasing model orientation.
The normalized rows (each evaluation divided by 16) are

    0 -1 -3  0 -3  1  0  0
    0 -1 -3 -4 -3  1  0  0
    1 -1 -2 -6 -2 -1  3 -1
    1 -1 -3 -4 -1  0  1  0
    1 -1 -4 -8 -2 -1  5 -1
    3  0  0 -6  0 -1  3  0
    2  0 -1 -6  1 -1  2 -1
    2  0 -3 -6 -1 -3  4 -1

The first primitive minus the second is the formal sum
of five-vertex masks \(2-11+9-4\), with subtraction of
tournaments understood. The pairs \(2,11\) and \(9,4\)
are exchanged by converse. The only odd-edge support among
the eight columns is 62, a four-cycle with one pendant vertex.
It alone survives on this difference, with value 4. This
explains the isolated comparison between these two rows.
At the raw Hamiltonian level the same difference vanishes:
the two pairs have path counts 3 and 5 respectively.
More generally this difference is annihilated by the
**entire odd-cycle packing polynomial**. Reversal carries
each packing to a packing of exactly the same lengths.
The cancellation still holds after adjoining arbitrary
tournaments on either side by ordinal sum, since a directed
cycle cannot cross a forward cut. Thus the isolated order-four
projection on the two primitive rows supplies no new packing
value by these operations. Conversely the path column alone
cannot even recover the total number of paths at order five.
The strong masks 8 and 12 have one Hamiltonian cycle each and
respectively nine and eleven paths. These give two concrete
boundaries for transfers to Chan–Pak.

For an output vector \(x\) put \(t_0=x_1-x_2\) in **one-based**
row indices, and let \(y\) delete row two from \(x\).
These are integral coordinates. Let \(Q\) delete row two
and the fourth column from \(M\). In the new coordinates
column four becomes \((4,d)\) where
\[
 d=(0,-6,-4,-8,-6,-6,-6)^\top
         =Q(-1,3,0,-1,0,-1,1)^\top .
\]
Consequently the image lattice is exactly
\(4\mathbf Z\oplus Q\mathbf Z^7\), including the converse
direction of containment.

The first four entries below, reduced modulo \(2,2,4,8\),
are coordinates \(r,s,u,v\) for the residual quotient.
\[
 U y=
 \begin{pmatrix}
 y_2-y_4\\ y_6-y_7\\ y_1-y_4+y_5+y_6\\
 -y_1+3y_2-y_3-y_4+y_5-y_6-y_7\\ y_1\\ y_2\\ y_5
 \end{pmatrix}.
\]
In fact \(U\) is unimodular and division of the rows of
\(UQ\) by \(2,2,4,8,1,1,1\) respectively gives the
unimodular matrix

    0  0  1  0  0 -1  0
    0  0  1  1  1 -1  0
    1  0  0  0  0  0  0
    0  0  1  0  0  0  0
    0 -1 -3 -3  1  0  0
    1 -1 -2 -2 -1  3 -1
    3  0  0  0 -1  3  0

Thus the residual lattice equals the integer vectors passing
the four named congruences. The third divided row picks the
path-graph column, whose value on a strong letter is its
directed Hamiltonian cycle count. The fourth picks mask 29,
the tree of degrees \(3,2,1,1,1\). This is a direct reduction
of the matrix, without the determinant recurrence.

## From these four coordinates to the binary board and 39

Take the row totals \(m_0,\ldots,m_7\) of a board. For the
lattice calculation allow arbitrary integer entries. The
integer Haar rows consist of the constant row and one
left-minus-right contrast per internal dyadic interval of
the eight leaves. Their span has as its exact quotient map
\[
 m\longmapsto
 (m_0+m_1\bmod2,\ m_4+m_5\bmod2,\
              \sum_{i<4}m_i\bmod4,\ \sum_{i<8}m_i\bmod8).
\]
Each Haar row maps to zero. The map is onto by filling
positions \(0,4,2,6\) successively. The Haar rows are
orthogonal, with squared norms \(8,8,4,4,2,2,2,2\).
Their index is the square root of the product, namely \(2^7\).
Hence the kernel is exactly their span. Equate the displayed
coordinates to \(r,s,u,v\) from \(Uy\) for the promised
isomorphism. The two mod-two readings, one mod-four reading
and one mod-eight reading are cumulative residues of the
same tree. The calculation concerns the integer lattice,
even when the input entries happen to be bits.

Use the [physical line basis](../05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT-RANK-SEVEN.md)
on this same tree. Each leaf receives one rank total. Each internal
node receives one left-child file aggregate and one full
diagonal per descendant leaf using the marked diagonal table.
The count is
\[
              8(1)+4(1+2)+2(1+4)+1(1+8)=39 .
\]
The checker verifies the 39 binary dimensions and all 46
ordinary line scans independently. The four congruences
above need just the eight integral rank totals. Exact rank
totals cannot in general be recovered from their parities.

There is a uniform identification with the
[39 sign-orbits](../05-knowledge/results/binary_39_alternating_63_golden_triples_20261206/README.md).
For \(0<a<16\), write \(a=2^j(2k+1)\), and take the
\(k\)-th interval of width \(l=2^j\) from zero. The kernel
of \(\operatorname{diag}(2,a)\) modulo 16 has coordinates
\(C_2\times C_l\). Send the nonzero class \((1,0)\) to
the base reading. For \(l>1\) the remaining nonzero
sign-orbits have unique representatives \((e,i)\) with
\(e=0,1\), \(1\le i\le l/2\). They index the descendant
diagonals by offset \(e l/2+i-1\). The sign quotient and
the dyadic tree now use the same marked coordinate at every
node. Their 39 labels are not 39 independent torsion
generators.

On a binary board put an integer unit at any one square.
Its residual image has order eight, since the last coordinate
is the total. A general parity ghost can evade those four
coordinates. For example the eight-cell integer board
\((1+x)(1+y)(x+y)(1+xy)\) read over \(\mathbf F_2\)
has zero line parities. As a zero-one board in the first four
rows its total there is 8. Translating it down by one gives
a four-row total of 6 and changes the mod-four coordinate.
This is a boundary on the use of the 39 binary readings.

## The remaining order four and the three space tilings

In \(\mathbf R^3\) put
\[
 D_3=\{a\in\mathbf Z^3:\sum a_i\text{ even}\},\qquad
 b=(1,1,1)/2,\qquad D_3^*=\mathbf Z^3\cup(b+\mathbf Z^3).
\]
The last lattice is the dual of the first. Testing \(e_i\pm e_j\)
forces equal fractional parts with twice that fraction integral.
The chain \(D_3\subset\mathbf Z^3\subset D_3^*\) has successive
indices two, and \(2b\) has odd sum. Thus the quotient is cyclic
of order four. Identify \(t_0\) with the class \(t_0 b\).
There are eight nearest nonzero points of \(D_3^*\), the
sign variants of \(b\). Their signs can label the three branch
decisions in the eight-leaf tree. Changing one sign changes
the class by two. The geometric quarter-turn
\((x,y,z)\mapsto(-y,x,z)\) induces inversion on this quotient.

These are the three Voronoi tilings, with unit conventions
fixed by those lattices.

| Centers | Cell at zero | Bounding inequalities |
|---|---|---|
| \(\mathbf Z^3\) | cube | \(\lvert x_i\rvert\le1/2\) |
| \(D_3\) | rhombic dodecahedron | \(\lvert x_i\rvert+\lvert x_j\rvert\le1,\ i\ne j\) |
| \(D_3^*\) | truncated octahedron | \(\lvert x_i\rvert\le1/2,\ \sum \lvert x_i\rvert\le3/4\) |

For verification a neighbor \(a\) gives \(2a\cdot x\le a\cdot a\).
The middle row comes from \(\pm e_i\pm e_j\). Its vertices
are \(\pm e_i\) and the eight sign variants of \(b\), found
by saturating three independent walls. The inequalities for
every other \(a\in D_3\) follow from
\(\max(2\|a\|_\infty,\|a\|_1)\le\|a\|_2^2\), using even sum
when the largest absolute entry is one. The final row comes
from \(\pm e_i\) and the sign variants of \(b\). The vertices
are signed permutations of \((1/2,1/4,0)\). Its six coordinate
faces are squares and its eight others are regular hexagons.
All remaining neighbors satisfy \(\|a\|_1\le\|a\|_2^2\),
including half-integral ones with some coordinate at least
\(3/2\) in magnitude.

Two planar cuts explain the change of moves.

* In \(z=0\) the integer layer gives the square grid. The
  \(D_3\) layer gives the checkerboard sublattice of even
  color, with shortest steps along the two diagonals. In
  \(D_3^*/D_3\), unit rook moves have class two and unit
  bishop moves have class zero. Every knight move also
  has class two, with squared length five instead of one.
  The displacements \(1+2\mathrm i\) and \(2+\mathrm i\)
  and their Gaussian rotations give all eight moves. A
  closed tour alternates colors and gives 32 visits per
  class. The pairing forgets legality and order. A unit
  rook step has the same class as a knight step, and no
  sequence of these planar moves reaches either odd class.
  The checker uses a [specific closed tour](../05-knowledge/results/nine_tilings_knight_62_clifford_20261204/README.md).
* In \(x+y+z=0\) all three lattices have the same section
  \(A_2\), since three half-integers cannot sum to zero.
  Its shortest steps are the six \(e_i-e_j\), yielding
  the triangular tiling. Their perpendicular bisectors bound
  its hexagonal dual cell, with inequalities \(|x_i-x_j|\le1\).
  Indeed any lattice vector in the plane is a sum of
  \(\|a\|_1/2\) such steps, sending units from negative
  to positive coordinates, and \(\|a\|_1\le\|a\|_2^2\).
  This section loses every nonzero class in the space quotient.

### A sharper test with the actual knight moves

Translate the eight legal knight offsets at an interior site to
a zero-one mask. Over \(\mathbf F_2\) their Laurent polynomial
\(K\) satisfies
\[
 x^2y^2K=(1+x)^2(1+y)^2(x+y)(1+xy).
\]
Indeed for \(u=x+x^{-1},v=y+y^{-1}\) the stencil is
\(uv^2+u^2v\). Thus every full neighborhood is a sum of
four translated basic four-line ghosts. On an ordinary eight
by eight board there are sixteen full neighborhoods and their
indicators are independent by cancellation in the polynomial
ring. The 25-dimensional line kernel modulo their span is
\[
 \{Q:\deg_x Q,\deg_y Q\le4\}\big/
      (1+x)(1+y)\{B:\deg_x B,\deg_y B\le3\}.
\]
Here we have divided by the common four-line factor. Exactly
nine coordinates remain, measured by the five row and five
column totals of \(Q\) with one common total. This is the
[ordinary line factorization](../05-knowledge/results/chess_four_line_rank39_knight_probes_20261204/README.md)
applied twice. The nine residual bits form an elementary
abelian group, unlike the connected torsion of order \(2^9\).
The full neighborhood and a sequence of tour edges are distinct
observations.

## The obstruction to splitting converse and a square root

On normalized columns, converse negates precisely the fourth
coordinate, by odd edge count. On the ambient output lattice
its conjugate \(R=M\operatorname{diag}(1,1,1,-1,1,1,1,1)M^{-1}\)
is integral. In the earlier coordinates
\[
             (t_0,y)\longmapsto(-t_0,y-t_0 d/2).
\]
Apply the four congruences in \(U\). Writing \(z=(r,s,u,v)\)
of orders \(2,2,4,8\), the induced map becomes
\[
            R(z,t_0)=(z+h t_0,-t_0),\qquad h=(1,0,2,0).
\]
Thus the fixed subgroup has \(t_0\) even and is exactly the
preimage of the integer layer \(\mathbf Z^3/D_3\). The index
two extension from this layer to the two half-integer classes
increases its binary length from eight to nine.

A section respecting converse would need a lift \((a,1)\)
carried to \((-a,-1)\). That would require \(2a=-h\), impossible
in the first mod-two coordinate. So even here a direct product
with independent reflection loses a compulsory bit.

There is nevertheless a square root on the torsion group.
In the order \(r,s,u,v,t_0\) define
\[
 S(r,s,u,v,t_0)=(r+s,\ s+t_0,\ u+2s,\ v,\ t_0+2s).
\]
All entries are reduced in their own cyclic groups. Substitution
gives \(S^2=R\) and order four. This square root uses a second
mod-two coordinate as a register. The geometric turn induces
the order-two action on the discriminant alone. The two
operations cannot be identified, and a square root already on
the real ambient matrix space of eight coordinates would be
impossible since \(\det R=-1\).

## The 31-to-32 chain with the same symmetry

Use the 32 elements of \(T/2T\) as names of basis vectors,
reserving the zero name for last. The induced permutation
\(\bar S\) acts by
\[
     (r,s,\bar u,\bar v,\bar t_0)\mapsto
       (r+s,s+\bar t_0,\bar u,\bar v,\bar t_0).
\]
It fixes eight points and its square fixes sixteen, so the
cycle sizes are \(4^4,2^4,1^8\). Partition the names into
eight blocks of four as follows.

| Blocks | Permutation inside each |
|---|---|
| 1–4 | one four-cycle |
| 5–6 | one transposition and two fixed names |
| 7 | two transpositions |
| 8 | four fixed names, including zero |

In every complete block take the four basis vectors and their
sum. Every permutation of this five-frame extends linearly
because its only relation is the full sum. Take the eight
internal alternating groups and a ninth permuting the first
five blocks, using fixed orderings within the blocks. The
first five inner permutations of the turn are all odd, so
conjugating an outer permutation by the turn inserts only
even inner permutations. Thus the turn normalizes the group
and the chain obtained by dropping the eighth internal factor,
then the outer factor, then the remaining internal factors.
Extend every group including the last by all translations.
All kernels are transitive and all actions are faithful.

Deleting the zero name leaves three unused basis vectors in
the last block. The same prescription gives eight steps on the
31 other names. Extending by the zero name completes the last
frame, retaining the same permutation of the old coordinates.
The order bound in
[Theorem 1 on binary five-frames](quillen-five-frames-and-binary-matrix-ranks.md)
shows maximality since the two five-valuations are eight and
nine. On the torsion side the extra step is an index two.
On the affine side it is an alternating quotient whose
order has one factor of five. This realizes both numerical
jumps on the same marked system, with the same quarter-turn
normalizing the affine construction.

The same turn admits a refinement of the torsion side into
eight binary steps within \(T^R\), then the last index-two
inclusion into \(T\). Indeed a nontrivial finite abelian
2-group preserved by an order-dividing-four automorphism
always has a fixed subgroup of order two. Its nonzero
elements annihilated by two form an odd set, so at least
one is fixed. Iterate on quotients by such subgroups.
The refinement is a choice. The fixed subgroup \(T^R\),
the last inclusion and the zero coordinate are specified
before making any of the choices.

The frames act on the free binary space of functions on the
names. They cannot act faithfully by automorphisms on \(T\)
itself. Indeed the reductions of elements annihilated by
\(2,4,8\) give an invariant flag with successive dimensions
\(2,2,1\) in \(T/2T\). The induced group lies in a block
triangular group of order prime to five. Automorphisms trivial
modulo two form a 2-group, by filtering \(1+f\) according to
\(f(T)\subseteq 2^iT\) and squaring. This rules out even a
single order-five automorphism of \(T\). A stronger claim
transporting the alternating chain directly into the torsion
automorphism group would therefore be false.

## Checks

The [checker](../04-computation/experiments/eight_binary_tilings_and_chess_lattices.py)
reconstructs the normalized matrix from labeled orientations
and graph orbits and tests the integral reductions. It also
checks the dyadic line basis, all 16 interior neighborhoods,
one actual tour, the sign-orbit counts, the full torsion
action, and the block decomposition on the 32 names.

    python3 -B 04-computation/experiments/eight_binary_tilings_and_chess_lattices.py
    python3 -OB 04-computation/experiments/eight_binary_tilings_and_chess_lattices.py
