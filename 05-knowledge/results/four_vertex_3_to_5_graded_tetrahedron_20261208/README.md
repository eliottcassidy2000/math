# A literal 3-to-5 tournament deletion and the fourth quadratic coordinate

This uses the [Riemann-sphere Hermitian model](../riemann_sphere_triangle_signature_20261208/README.md), [Petersen 3×5 and the flat competitor](../petersen_3_5_15_flat_and_spc_20261208/README.md), [ideal-square Fermat ray](../fermat_berggren_fibres_moore_20261208/README.md), [four-vertex Nemenyi/quartet coherence](../four_vertex_pentagon_quartet_atlas_20261206/NEMENYI-COHERENCE.md), and [square-sum/Pollock repairs](../square345_pollock_20261203/README.md). The custom f and g prompts distinguish a cross term and a hidden lift. We formalize those separately, without asserting that an unspecified symbolic identity holds.

## The 3 → 5 gate is restriction of paths, not just a numerical match

Start with the triangle on (0,1,3) where 0→1→3→0. Add a transitive twin 2 of middle vertex 1, with 1→2. The resulting tournament is the transitive order 0<1<2<3 except for the marked back arc 3→0. Its five paths, grouped by actual deletion of 2, are:

| Triangle path (after deleting 2) | Tournament paths |
|---|---|
| 013 (no back arc) | 0123 |
| 130 (middle before back arc) | 1230, 1302 |
| 301 (middle after back arc) | 2301, 3012 |

So deletion gives fibers 1,2,2. There is also a genuine involution on the refined records: fix the nonseam path, and for a seam path move vertex 2 from one side of 3→0 to the other, restoring increasing order within each side. Its quotient is exactly the triangle's three paths. It is a port move, not the anti-automorphism of the tournament. The true converse (reverse the word and maps i to 3−i) has 3 fixed paths and one exchanged pair. And the C3 action of the source triangle cannot lift through deletion, because it moves the singleton fiber to a doubleton. A marked singleton is needed, not deducible from the triangle's unmarked cyclic symmetry.

For any chain of r internal vertices with the one backward seam, all paths are either the reference increasing path or an increasing subset on the side before the seam, followed by the complementary increasing subset on the side after. This is a bijection. Weight membership in the first subset by z_i. The full polynomial is P=1+∏(1+z_i), and deleting the newest internal vertex is precisely forgetting its membership bit, with no bit for the nonseam path. For r=2:
    P(u,v)=1+(1+u)(1+v).
The four subset records are a square, but the fifth is not a fifth bit pattern. At all ones the multiplicity recurrence is H' = 2H−1, with H=1+2^r. This includes all Fermat heights when r itself is a power of two but is far too restrictive to solve Chan–Pak.

A separate use of the same four vertices uses two freely flippable arc contacts. Start at the transitive order and flip 0→2 and 1→3 selectively. The score multisets are 0123,0222,1113,1122 for neither, first, second, and both. They are exactly the four isomorphism classes; the two middle boards are converse, and H=1+2x+2y for flip bits x,y. This is an affine square of *boards*. It is not the same object as the conditional-square-plus-one of paths on its final board (isomorphic to the one-seam board). The zero mixed finite difference of the scalar board counts does not erase the product term uv in the path polynomial.

## An arithmetic dictionary for the two missing operations

Use addition for the union of distinguishable alternatives, multiplication for independent choices, and exponentiation for repeated independent choices of the same type (for example 2^r). This is not an assertion that these operations are literally three unequal legs. An exact Pythagorean carrier is the rank-one Hermitian matrix vv*, v=(m,n). For real m,n it has three independent output coordinates
    a=m²−n², b=2mn, c=m²+n²,   with a²+b²=c².
In a complex chart the fourth real coordinate is d=2 Im(m conj(n)); then
    a=|m|²−|n|², b=2 Re(m conj(n)), c=|m|²+|n|²,
    a²+b²+d²=c².
The null-cone relation is precisely det(vv*)=0. The Pythagorean triple is the real section d=0; projectivizing the full positive null cone gives CP¹. This is a genuine hidden-coordinate completion, not just four symbols matched to four vertices.

For the custom f/g ideas, one precise pair of jobs is:
* f(A,B)=A+B+1. If T_n=n(n+1)/2, then T_{f(A,B)}=T_A+T_B+(A+1)(B+1). Partition an ordered set into blocks of sizes A+1 and B+1 and count internal and crossing pairs; the third term is all named cross-block pairs. Equivalently (A+1)(B+1)=f(A,B)+AB. This is the same product as the four two-port subset records. The separate singleton of the tournament model comes from the path that bypasses the seam.
* g_m(X)=(r,N) with X=r+mN and 0≤r<m, m=AB>0 when both labels are positive. The residue is the small readout; the quotient retains the lift and carries. The literal equation q=ABq over Z would force q=0 except at AB=1, and cannot define a general residue. On the marked tournament, deletion is the coarse readout and the seam bit is the lift, but the singleton shows why the fibers need not be equally sized. The marked lift is a typed inverse, not a new globally defined exponentiation.

The f-cross record and g-lift explain complementary losses: one forgets interaction between two blocks; the other forgets which state above the same scalar value was used.

## Where the geometric analogy is exact, and where it stops

There is a shape-preserving map from the five spherical regular types to the three flat types: send the tetrahedron (3,3) to the self-dual square tiling (4,4); send (3,4),(3,5) to (3,6) and their duals to (6,3). This is a map of these lists with their dualities, not a geometric degeneration of the solid. Over the three targets it has fibers 1,2,2, so after labeling the two dual pairs it is isomorphic as a marked 3-to-5 refinement to the one-twin deletion. The geometry is set by the angle-excess boundary (p−2)(q−2)=4 versus <4. The Berggren ternary tree is a separate source of ordered addresses: distinguish the back side, then keep three forward choices. Its commutative quotient yields triangle slices and tetrahedral cumulative counts, whereas the square seam model retains a different set of choice bits. In figurate numbers the dimension-raising operation is summation, S_3(n)=Σ_{j≤n}S_2(j)=binom(n+2,3), not an arbitrary change of degree by analogy.

Degree-two Moore graphs supply all odd cycles as diameter varies. For degree three and diameter two, Moore closure forces Petersen, and its 4-simplex duad representation supplies the exact 3×5 atlas. The cubic neighbor constraint and the spherical angle constraint are independent; a Fermat prime ≥17 still cannot give a Platonic face. The four-vertex tournament encodes the specific split of coarse choices into refined records. It does not prove the classification of either graphs or regular solids, nor imply the Pollock conjectures. What transfers to Pollock/Chan–Pak constructions is the exact distinction between controlling each scalar choice and realizing all joint choices with their compatibility.
