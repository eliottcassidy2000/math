# Recursive chess tiles, a finite-field Keller obstruction, and the triangular dual hidden in knight moves

Builds on [the chess rank-39 result](../chess_four_line_rank39_knight_probes_20261204/README.md), [the genus-two 15-pair flag](../fifteen_flag_39_and_joint_marks_20261204/README.md), and [the Mazur/Ogg versus binary geometry atlas](../fifteen_binary_geometry_moore_obstruction_20261201/README.md). This does not settle the characteristic-zero planar Jacobian conjecture.

## 1. Recursion and an exact torsion firewall

Use the signed four-direction ghost polynomial
\[
D(x,y)=(x-1)(y-1)(x-y)(xy-1).
\]
The kernel on an \(N\times N\) board consists of multiples \(DQ\) of bidegree below N. The four irreducible factors are distinct over every field, including characteristic two, so rank is \(6N-9\) for \(N\ge3\), regardless of the characteristic. In particular the integer line-scan map has only unit nonzero Smith invariants, since any nonunit invariant would lower its rank modulo a prime. **Its cokernel is torsion-free.** Neither the Ogg primes nor the elliptic torsion classes are selected by rank changes in these scans.

Compose base-eight tiles by placing polynomial boards at \(x^{8i}y^{8j}\), or tensor a seed by taking a product of scale substitutions. Every individually invisible tile gives an invisible large board, but the converse fails for large boards. At \(N=8^r\), independently invisible \(8\times8\) tiles account for \(25(N/8)^2\) dimensions, out of \((N-3)^2\); the difference is cross-seam cancellation. A different construction is the \(r\)-fold tensor of the 25-dimensional ghost space, of dimension \(25^r\) by unique base-eight digit expansions; do not confuse these spaces.

For a single tensor seed define
\[
D_r=\prod_{j=0}^{r-1}D(x^{8^j},y^{8^j}).
\]
It is an actual signed board of bidegree at most \(3(8^r-1)/7\), with noninterfering digit positions. In characteristic two it is exactly \(D^{(8^r-1)/7}\) by Frobenius. If \(F\equiv I\pmod D\) coordinatewise, compositions preserve this congruence. But polynomial-map composition and the coefficient-board tensor are different operations: only the first is governed by the Jacobian chain rule.

## 2. A single \(8\times8\) countermodel to a binary Keller proof

Over \(\mathbb F_2\), take \(F=(x+D^2,y)\). The ghost \(D^2\) fits in one board (bidegree at most 6). All four direction readouts agree with those of the identity, and \(\det JF=1\) exactly, by Frobenius. At \(y=0\) its first coordinate is \(x^4+x^2+x=x(x^3+x+1)\). The irreducible cubic splits in \(\mathbb F_8\), so four **distinct** points of \(\mathbb F_8^2\) map to \((0,0)\). In the bit convention where the element 2 satisfies \(2^3+2+1=0\), the first-coordinate table at y=0 is \(0,1,0,1,0,1,0,1\) on the eight labels. This does not contradict characteristic-zero JC; it rules out an argument that uses only these binary identities and also purports to exclude collisions.

More generally, for a finite chosen bank of primes, let \(L\) be their product and use \(F_L=(x+D^L,y)\) over the integers. All those reductions have determinant 1 and the same four scans as the identity. The characteristic-zero determinant is \(1+LD^{L-1}D_x\ne1\). This applies even if the bank is exactly the 15 Ogg primes. It is a finite-bank obstruction with no coefficient bound; sufficiently many modular checks coupled with a proved coefficient bound can of course certify a determinant identity, not by themselves polynomial invertibility.

The positive arithmetic connection is different: [Mazur's 15 classes](https://www.numdam.org/article/PMIHES_1977__47__33_0.pdf#page=125) are torsion types of rational elliptic curves; [Ogg's 15 primes](https://celebratio.org/Ogg_AP/article/1157/) are the prime levels at which the Fricke quotient has genus zero, equivalently all supersingular j-invariants are rational over the prime field. The literal 15-label geometry from the previous note is the nonzero 2-torsion of a genus-two Jacobian over an algebraic closure. These three classifications carry different structure. In particular cyclic *prime* torsion over Q uses 2,3,5,7, whereas the only prime orders of crystallographic plane rotations are 2 and 3. Order 7 splits these tests cleanly and is not a lattice rotation.

## 3. Characteristic-zero progress: exact rigidity for the pure recursive ansatz

Over characteristic zero let \(F=I+(U,V)\) where U and V are finite constant-coefficient linear combinations of the \(D_r,\ r\ge1\). Then
\[
\det JF=1\quad\Longrightarrow\quad U=V=0.
\]
Proof. The top homogeneous form of \(D_r\) is \(x^{2M_r}y^{2M_r}\prod_{j<r}(x^{8^j}-y^{8^j})\), \(M_r=(8^r-1)/7\); its root directions strictly increase as r grows. A linear elimination of the largest common scale puts two linearly independent combinations into distinct highest scales. Their leading forms cannot have zero Poisson bracket: for degree m,n homogeneous forms A,B the condition \(\{A,B\}=0\) implies \(B^m/A^n\) constant (dehomogenize and take a derivative of the ratio), hence they have the same root directions. Therefore \(\det J(U,V)\) has a nonzero highest term, of degree above anything in \(U_x+V_y\); the linear elimination changes the bracket only by a nonzero constant. If the two perturbations are dependent, the bracket vanishes but the Jacobian condition forces a single polynomial to have zero derivative in a nonzero constant direction. Its top form would have only one root direction, contradicting the presence of x, y, and x-y. QED.

Two checks of the boundary:
* With arbitrary ghost-multiple corrections, unequal degrees m,n in a nontrivial Keller candidate must have gcd at least 3. Their highest forms must be powers of a common homogeneous form of degree gcd(m,n), by the same Poisson argument, and that form needs at least the three distinct directions in \(D_{\rm top}=x^2y^2(x-y)\). This is a necessary test, not a classification.
* For arbitrary ghost-multiple corrections with the additional **char-zero trace identity** \(U_x+V_y=0\), the determinant equation does force identity. Write \((U,V)=(H_y,-H_x)\) by polynomial integration. Then \(\det\mathrm{Hess}(H)=0\), also for its top homogeneous part. A nonzero homogeneous binary form H_d with vanishing Hessian is a power of one linear form: in the chart \(H_d=x^dh(y/x)\) the test is \(d h h''-(d-1)(h')^2=0\), and a root of multiplicity \(0<m<d\) gives a nonzero leading coefficient \(m(m-d)\). Its highest nonzero derivative cannot contain the three different linear factors of \(D_{\rm top}\). Thus a promising closure condition is trace zero, but the determinant and line readouts alone do not currently imply it.

Also any actual polynomial automorphism congruent to identity modulo D must be identity: its first coordinate minus 1 is irreducible but divisible by x−1, and its second coordinate minus 1 is irreducible but divisible by y−1. Fixing the two lines pointwise forces the constants to be 1. So finding a nontrivial characteristic-zero Keller map in this slice would itself be a genuine counterexample. The inverse problem in this slice, or a reduction from all planar Keller maps to this slice or to the pure recursive ansatz, has not been proved.

## 4. A literal square–hexagon–triangle graph bridge

The rank/file nearest-step graph is the square lattice. The ordinary bishop unit diagonals make two rotated square lattices, one on each chess colour, rather than a triangular lattice. For the knight layer on the infinite board, choose three moves from each even-colour vertex to the odd colour:
\[
u=(1,2),\quad v=(2,1),\quad w=(-1,2).
\]
The differences \(v-u=(1,-1),w-u=(-2,0)\) span the entire even-colour index-two lattice (determinant magnitude 2). Identifying the odd colour with its translate by u, the edges are precisely \(b\) to \(b,b+(v-u),b+(w-u)\) on the opposite sheet. This is the combinatorial hexagonal honeycomb. Its two-step graph on even-colour vertices is the triangular lattice, with six steps \(\pm(v-u),\pm(w-u),\pm(v-w)\). The Euclidean chess embedding need not make the faces regular; an affine chart supplies the usual combinatorial realization. The full knight graph and finite tour are not this honeycomb: the restricted graph already isolates corner (7,7) on the finite board. The next finite analogue must restore boundary connections without forgetting the three interior ports.

So the square scan, the bipartite hexagonal lift, and the triangular two-step quotient are genuine local relations. For planar JC the next required relation is nonlinear and signed: control the cross-seam products in \(\det J(U,V)\) or prove the trace identity in a genuinely exhaustive normal form. Board rank, finite reductions, or local tiling regularity alone do not provide it.
