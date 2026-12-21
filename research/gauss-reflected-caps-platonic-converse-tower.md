# Reflected solid caps and the exact three-to-five tournament lift

This links the [27/125 norm shells](gauss-moore-pollock-27-125-orthogonal-shells.md), the [Pollock two/three-direction height laws](pollock-moore-two-three-direction-square-box-height-law.md), the [Platonic dual/torsion atlas](../05-knowledge/results/platonic_fermat_torsion_budgets_20261201/README.md), and the [marked tower register](lagrange-automorphism-tower-recaman-tournament-membership-register-and-halting-variants.md).

## One seam, three cap geometries

In [0,m]^3, the planes x+y+z=m,2m cut off reflected tetrahedra and leave a combinatorial octahedron, whose vertices are the binary weight-one and weight-two points scaled by m. Assign the planes to the middle when counting integer sites. By stars-and-bars each cap has binomial(m+2,3) points (sum at most m−1 at the bottom); the remaining count is (m+1)^3−2 binomial(m+2,3). This gives 4|19|4 and 20|85|20. In the ordinary cubic metric the caps are right tetrahedra and the slab edges have two lengths. In the FCC primitive-cell metric I+J all edges of the slab and both tetrahedra have equal length, as Riemann pointed out. The cap comparisons below instead use the ordinary Euclidean metric in each stated Voronoi cell.

For comparison center all cells and write s=x+y+z. The cube C is |x_i|<=1; the rhombic dodecahedron R is |x_i|+|x_j|<=1 for all pairs; the truncated octahedron T is |x_i|<=1 and sum |x_i|<=3/2. These are coordinate versions of the cubic, FCC, and BCC Voronoi cells (see [Conway–Sloane](https://neilsloane.com/doc/fedorov.pdf)). All have the same signed coordinate permutations. In all three, preserving the nominated unoriented body diagonal gives H=S3 × C2: a permutation of coordinates and simultaneous sign change. The two factors track tangential permutations and cap swap separately. A W-equivariant radial map between the cells can keep the body diagonal, but need not preserve flat caps.

The difference is exact: the maximum of s is a vertex for C and R, and a whole hexagon for T. In the above normalizations the upper cap of height delta in the s-coordinate, for 0<=delta<=1/2, has volume

    C: delta^3/6
    R: 2 delta^3/3
    T: 3 delta/4 + 3 delta^2/8 + delta^3/24.

For C write x_i=1-u_i, then sum u_i<=delta. For R write u_i=1-(x_j+x_k); these are nonnegative with sum at most 2delta, with Jacobian 2 in absolute value; here s>=1 ensures all x_i>=0. For T let s=3/2-u. The positive part of the slice, with area divided by sqrt(3), is (s²−3(s−1)²)/2=3/4−u². At most one coordinate is negative away from the endpoint s=1. For a chosen negative coordinate -a, 0<=a<=u/2, the two positive coordinates have sum s+a and the resulting strip contributes integral_0^(u/2) (2−s−a) da. Summing three strips and integrating 0<=u<=delta proves the expression. Thus a common symmetry group does not preserve the cap height exponent: FCC keeps tetrahedral corners, the BCC cell has a hexagonal cap with linear leading volume.

## A natural set of five tournament types

Independently observed by Lagrange in the seminar: take exactly the decomposable, nontransitive tournaments on five vertices. A tournament's strongly connected components have a total order, and converse reverses this word and takes the converse of every component. A nonsingleton component has size at least three. Hence there are exactly these words:

    1|3|1                      fixed
    3|1|1  <-->  1|1|3          a pair
    4|1    <-->  1|4            a pair

The size-3 component is a directed triangle. The unique strong tournament on four vertices has scores (1,1,2,2): if the two score-two vertices are a→b, b beats both low vertices c,d, a beats exactly one (say c), and c→d is then forced. It is rigid (preserve the intrinsic order of each two-vertex score class) and self-converse by uniqueness. The fixed word is exactly the central triangle with one cap on either side; the second pair is the seam after one cap and the triangle have been replaced by a single strong block.

Thus forgetting which way converse points gives exactly three types, and restoring it resolves them into one fixed type and two pairs. This is the same involution decomposition as tetrahedron | cube-octahedron | dodecahedron-icosahedron, not a map equating the solids' symmetry groups with the tournament groups.

## Why the ordinary tower loses the split

An automorphism preserves the ordered components. The three words containing a size-3 component all have ordinary Aut=C3, and both containing the size-4 component have trivial Aut. The ordinary towers therefore forget the distinction between the fixed word and the first pair (both C3 → C2 → 1). Keep instead the permutation group allowing either preservation of every arc or reversal of every arc. On 1|3|1 it is C3 ⋊ C2=S3: the reverser swaps the caps and reflects the cycle, inverting its rotation. S3 is complete, so this first rung remains fixed. The paired words admit no self-reverser individually, so their towers remain C3 → C2 → 1 and 1, respectively. A member and its opposite still have the same tower; retaining a direction mark is necessary to tell the two shores apart.

On the geometric side the analogous bit loss is an explicit abstract automorphism. Write elements of H as (g,e) in S3 × C2. The shear (g,e) ↦ (g,e+sgn(g)) exchanges the cap-preserving subgroup e=0 and the orientation-preserving subgroup e=sgn(g); here sgn is written additively. It is not induced by conjugation in the ambient signed-permutation group: H is its own normalizer there, since its coordinate 3-cycle cycles the other three body diagonals, and every inner automorphism preserves the cap character. This distinguishes an abstract group symmetry from one induced by geometric gluing.
