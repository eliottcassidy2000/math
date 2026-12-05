# Three right-triangle readings of the chessboard and its tiling ports

This combines the [39 weighted flag](../fifteen_flag_39_and_joint_marks_20261204/README.md), the [rank-39 ordinary line scan](../chess_four_line_rank39_knight_probes_20261204/README.md), the [two-tiling matrix interface](../matrix_tiling_trijection_five_states_20261205/README.md), and the [triangle from reflected tournament presentations](../metagraph_blue_triangles_frobenius_20261205/README.md).

## 1. The three flank pairs are exact angles of the square transpose

Transpose on a \(d\times d\) board has \(d\) fixed cells and two equal sheets of \(\binom d2\) cells. Its fixed fraction is \(1/d\). Swapping the legs of the normalized right triangle replaces a half-angle tangent \(t\) by \((1-t)/(1+t)\). This sends \(1/d\) to \((d-1)/(d+1)\), so the flank pairs are not merely numerical matches:

| side \(d\) | fixed fraction of square | complementary odd pair | primitive triangle, odd leg first |
|---:|---:|---:|---:|
| 2 | \(1/2\) | \((1,3)\) | \((3,4,5)\) |
| 4 | \(1/4\) | \((3,5)\) | \((15,8,17)\) |
| 8 | \(1/8\) | \((7,9)\) | \((63,16,65)\) |

Indeed the Gaussian square \((d+i)^2=d^2-1+2di\) produces these two legs, with hypotenuse \(d^2+1\). This is also a literal distinction among chess directions. A rook direction squares to the real axis; an ordinary bishop direction to the imaginary axis. The knight displacement \(2+i\) squares to \(3+4i\), the first nondegenerate triangle. The longer \((4,1)\) and \((8,1)\) are leaper analogues, not ordinary knight moves; the latter does not fit inside an 8-by-8 board. The actual four-vertex strong tournament realizes fraction \(3/5\); the mixed five-core with three blue out of nine realizes \(1/3\). A tournament fraction \(7/9\) was not found through order eight; the square-board interpretation does not require that realization.

Now give the eight row/column labels their three-bit names. Unordered pairs \(i<j\) split by their highest differing bit into groups of \(4,8,16\). The level with sibling size \(h\) contributes \(h^2\) across each of \(8/(2h)\) binary-prefix siblings. These are **exactly the flank sums**, and every pair contributes one cell in each of the two transpose sheets. This is distinct from the old 39 weighting \(8(1)+4(3)+2(5)+1(9)\), which weights the eight leaves and seven internal prefixes. At a node of that tree the weight is one plus the number of descendant leaves, except at a leaf where there are no proper descendants. Hence 39 is 15 nodes plus 24 proper ancestor–leaf incidences, not the size of a sheet.

## 2. The rank-39 observable has its own exact \(13+13+13\)

Let \(L\) send a board to its ordinary rank, file, and two diagonal sums. Its kernel on a square of side \(d\ge3\) consists of
\[
 DQ,\quad D=(x-1)(y-1)(x-y)(xy-1),\quad \deg_x Q,\deg_y Q\le d-4,
\]
by the four line identities (see the [discrete tomography source](https://pub.math.leidenuniv.nl/~tijdemanr/DiscTom.pdf)). Let \(W\) be the vector space of attainable line data, the board space modulo these ghosts. Besides its numerical rank \(6d-9\), \(W\) has the following exact transpose structure:
\[
 W\ \cong\ (\mathrm{fixed})^{\,2d-3}
        \oplus (\mathrm{swapped\ pair})^{\,2d-3}.
\]
The isomorphism is a choice of basis, not a canonical assignment of a particular line to each one-dimensional component. At \(d=8\) this means 13 fixed channels and two 13-dimensional sheets. The dimension ratio is \(13/39=1/3\), giving \(3,4,5\); the raw board's position ratio \(8/64=1/8\) instead gives \(63,16,65\).

**Proof in characteristic other than two.** Board transpose has plus/minus dimensions \(d(d+1)/2,d(d-1)/2\). Swapping \(x,y\) negates \(D\), so the quotient loses the minus/plus dimensions, respectively, from the \((d-3)\times(d-3)\) coefficient square of \(Q\). The remaining plus/minus dimensions are \(4d-6,2d-3\). A swapped pair contributes one of each, while a fixed channel contributes only plus.

**Binary proof.** On the board \(N=\sigma-I\) has image the symmetric matrices with zero diagonal, of dimension \(\binom d2\). A symmetric ghost comes from symmetric \(Q\); in characteristic two every such \(DQ\) has zero diagonal since \(D\) has no diagonal terms and symmetric off-diagonal terms pair off in each diagonal coefficient of the product. Thus all \((d-3)(d-2)/2\) symmetric ghosts lie in the image. The induced \(N\) on \(W\) has square zero and rank \(2d-3\), so there are \(2d-3\) two-dimensional swap blocks and \(2d-3\) one-dimensional fixed blocks. This avoids an invalid division by two on binary data.

Ranks/files alone have one fixed total and \(d-1\) swapped pairs. They split off equivariantly: prescribe the row and column sums by filling a chosen row and the matching column, choosing the corner entry by the common total. The additional ordinary diagonal information therefore has \(2d-4\) fixed channels and \(d-2\) swapped pairs. At order eight the old **15+24** is exactly \((1+7+7)+(12+6+6)\). These are invariant-space counts, not material points.

## 3. Where 28 and 11 become real line ranks, and where the transport fails

Three scan directions (rows, columns, either ordinary diagonal family) have rank \(4d-4\) by the degree-two version of the ghost factorization. Thus \(d=8\) is the nontrivial square size where that rank equals the raw transpose-sheet size \(\binom d2\). The fourth family then adds 11 dimensions: here \(39-28=11\) is the gain from measuring another direction. In fact the scan ranks go \(8,15,28,39\), with successive gains \(8,7,13,11\).

But equality of these two 28s does **not** make three line directions a basis for one strict triangular tiling. With the opposite sheet and main diagonal known, the ranks restricted to the free 28 slots are:

| scans | restricted rank |
|---|---:|
| ranks and files | 13 |
| plus \(i+j\) lines | 22 |
| plus \(i-j\) lines instead | 18 |
| all four | 25 |

To see this, a ghost supported on \(j>i\) must have its lowest \(j-i\) grade at least 1. The lowest grade of a polynomial product is additive (multiply the nonzero initial forms); therefore the quotient polynomial must start at grade \(2,3,2,3\) respectively when the families are as listed. At size 8 the allowable quotient square sizes are \(7,6,6,5\); counting the quotient coefficients above those grades gives \(15,6,10,3\) ghosts. With all four directions the three remaining ghosts are \(y^3 D,y^4 D,xy^4 D\) in zero-based row/column exponents. The cells \((0,4),(0,5),(1,5)\) give a triangular invertible readout on these ghosts. Thus the four scans plus **three explicit marked cells** are sufficient and optimal to decode one free half when the other half and diagonal are known.

If instead the two halves are linked as the ordinary adjacency matrix of an eight-vertex tournament, differences of boards are exactly binary symmetric matrices with zero diagonal. Then the four line observations retain exactly 13 independent comparison bits, by the rank calculation for \(N\). This is different from the 25 bits seen on a single free half. It is another reason to keep the receiving tiling in the matrix-port interpretation.

## 4. A knight tape cannot inherit the same transpose symmetry

Transpose is a symmetry of legal knight moves, but a closed knight tour cannot be invariant under it: a nonidentity symmetry of a cycle fixes at most two vertices, whereas the board transpose fixes eight squares. See also [Knuth's knight-tour discussion](https://www-cs-staff.stanford.edu/~knuth/fasc8a.pdf#page=86). An open spanning path has the analogous obstruction (a nonidentity path symmetry fixes at most one vertex).

More quantitatively, the shared edges of any tour and its transpose form a path forest. Every fixed square lies in a fixed component. Each fixed path contains at most one fixed square, since a nontrivial reversal fixes at most its midpoint and no knight edge joins two diagonal squares. There must be at least eight components, so the overlap is at most **56 edges**. The bound of 56 is sharp for arbitrary transpose-invariant spanning knight path forests: use the following paths on or above the diagonal, each starting at its unique diagonal site, then append their transposed reversed branches on the other side. Labels are \(8i+j\).
```
0
9 19 2 12 29 23 6
18 1
27 10 4 14 31
36
45 30 47 37 20 3 13 7 22 28 11 5 15 21 38 55
54 39
63 46
```
The paths cover the 36 upper-or-diagonal sites once. This certificate alone does not extend the forest to a closed tour.

There is also a measurement consequence. If a transpose-invariant knight path forest is used for edge XOR probes, a *single* absolute cell bit cannot recover all four ordinary scans. The fixed corner squares \((0,0)\) and \((7,7)\) lie in distinct components. Each is itself the unique cell on an ordinary \(i+j\) diagonal, so its unknown component flip must be fixed by an absolute measurement. This is a sharper distinction than saying that the chessboard and tournament both have two sheets: a geometric decomposition of the state space need not be a symmetry of its serial reading.
