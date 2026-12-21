# One octahedral slab and two tetrahedral shores: a literal 3→5 lift

The common structure is an involution with one fixed object and two exchanged pairs after refinement. There is an exact cube partition and an explicit strongly connected tournament realizing it. The ordinary automorphism tower remembers the dimensions of the two eigenspaces, but not the five marked addresses.

## 1. The Pollock cube and its reflection

Let (x,y,z) range over {0,...,n−1}³, put s=x+y+z and m=n−1. The lower corner is s<m, the upper is s>2m, and the slab is m≤s≤2m. Central reflection R sends s to 3m−s, exchanges the corners and preserves the slab. The two corners have T(n−1)=binom(n+1,3) sites each; the slab has O(n)=n(2n²+1)/3:

    n³ = O(n) + 2T(n−1).

The continuous convex slab in the cube is an affine octahedron, with precisely the six cube vertices other than the two opposite corners. It is not a regular octahedron in the original orthogonal metric. The strict corner convention allocates both separating planes to the slab, so the formula does not double-count lattice sites.

Mark each corner by the parity of its distance in unit coordinate steps from its own tip: s on the lower shore and 3m−s on the upper. R preserves that mark. Starting at n=3 both marks occur, so the three labels (slab, lower, upper) refine to five, of which one stays fixed and two pairs are exchanged. The refinement is not just a label count: the even-minus-odd shore size is

    Σ_(j=0)^(n−2) (−1)^j binom(j+2,2)
      = n²/4 for even n, and −(n²−1)/4 for odd n.

Group successive even/odd terms to obtain the formula. Checked all 815,408 sites for n=2,…,42. This is an exact identity among Pollock summands, not a proof that arbitrary integers have the required representations.

## 2. Where the rhombic and truncated cells sit

The same inventory of one octahedron and two tetrahedra appears in an FCC fundamental volume, now as regular Delaunay cells; see [Hales, Dense Sphere Packings, figures 1.7–1.10](https://assets.cambridge.org/97805216/17703/excerpt/9780521617703_excerpt.pdf). In the even-sum sublattice D₃ of Z³, the octahedral centers form the odd-integral coset and the tetrahedral centers are (1/2,1/2,1/2)+Z³, split into two cosets modulo D₃. Negation preserves the first coset and swaps the last two. The regular cell inventory is distinct from the orthogonal cube's affine slab partition.

On the Voronoi side the **lattice** involution is dualization under the ordinary dot product. Cubic Z³ is fixed. FCC D₃ is paired with BCC D₃* = Z³ ∪ ((1/2,1/2,1/2)+Z³). The respective Voronoi cell descriptions at the origin are

    cube:                    |x_i| ≤ 1/2
    rhombic dodecahedron:    |x_i|+|x_j| ≤ 1 for i≠j
    truncated octahedron:   |x_i| ≤ 1/2 and Σ|x_i| ≤ 3/4.

For D₃, the candidate cell has extreme points ±e_i and (±1/2,±1/2,±1/2); for any nonzero even-sum integer vector v, both 2 max|v_i| and Σ|v_i| are ≤||v||². Its facet inequalities are forced by v=±e_i±e_j. For BCC, the integer comparisons follow from |x_i|≤1/2. A half-integral vector has absolute coordinates 1/2+a_i with a_i nonnegative integers; its scalar product is bounded by 3/8+(Σa_i)/2 ≤ ||v||²/2. Its inequalities are forced by unit coordinate vectors and the eight half-diagonals. This proves the cells from the nearest-lattice-point test. These polyhedra are not being asserted to be polar duals. The cube is fixed as a *lattice type*, not as a Platonic solid under vertex–face duality.

The regular-map version in the [three-tilings/five-solids atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) has the same signed profile: one fixed plus one pair in the plane; one fixed plus two pairs on the sphere. The fixed labels are square tiling and tetrahedron respectively, so “stays” means fixed by the relevant involution, not literally the same solid.

## 3. Realize the five named parts by a tournament

On vertices 0,…,4 take out-neighbor sets

    0:{2,4}  1:{0}  2:{1}  3:{0,1,2}  4:{1,2,3}.

It is strong by the Hamilton cycle 0→4→3→2→1→0. Degrees give the singleton {0} and the pairs {1,2},{3,4}; the directed edge inside each pair kills any possible automorphism swapping them. Arc reversal is realized by τ=(1 4)(2 3), checked on the ten arcs. Thus it is rigid and self-converse, with distinct addresses for all five vertex roots when orientations are preserved. Identify 0 with the slab, {1,4} with the even corner tags and {2,3} with the odd tags. Forget the parity tag to recover the three cube parts equivariantly, or *identify converse roots* to obtain a different three-element quotient with trivial residual involution. Conflating those two quotients loses the reflection on the shores.

The tournament also has no proper nonsingleton module: test each subset U of sizes 2,3,4 by requiring every outside vertex to beat either all or none of U. The counts are 0,0,0. Replace each vertex by a directed triangle. The triangles are intrinsic maximal proper modules: a module meeting more than one triangle projects to a module of the base; if it meets all five but omits part of some triangle, an omitted vertex there has both wins and losses against the other four triangles, impossible. Thus ordinary Aut of the decorated tournament is C₃^5. Its signed group of automorphisms and anti-automorphisms is

    G = F₃^5 ⋊ C₂,    with the involution acting as −τ.

Use the same local reflection in each triangle to invert rotation and make the signed lift an involution. Its + eigenspace has dimension 2, and its − eigenspace dimension 3: each paired pair contributes one of each kind, and the fixed block contributes a − direction. In intrinsic group terms the two spaces are Z(G) and [G,G]. The ordinary first automorphism rung of this signed group is exactly

    Aut(G) ≅ GL₂(3) × (F₃^3 ⋊ GL₃(3)).

Indeed the unique Sylow-three subgroup V is characteristic, an automorphism on V must commute with the involution (since every representative of its nontrivial quotient acts the same way), and the image of the involution is vτ with v in the − eigenspace. These constraints are sufficient. In particular GL₂(3) freely mixes the two + directions: for example, it can shear one signed pair difference by the other. The underlying ordinary tower detects 2+3 but does not canonically recover the two named pairs or the five original coordinates. A marked tower that keeps the coordinate lines forbids that shear. This is a finite example of information loss, not a periodic or unbounded tower claim.
