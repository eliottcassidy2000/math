# Linear-first-coordinate Keller pencils: arbitrary parameter degree

Ordered session 096. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000096-shamir-prime-field-leakage-resilient/README.md). Independent algebra.

**Theorem.** If G_t=(x+t p(x,y), y+Σ_{i=1}^d t^i b_i(x,y)) is Keller identically in t over C, then every G_t is a polynomial automorphism. No upper bound on d. This generalizes the quadratic-parameter theorem of session 095, and closes 78 further named five-layer rank-three cases.

## Proof via commuting rational derivations

If p_y=0, the first coordinate depends only on x, and the Keller identity forces its derivative to be a unit; hence p is constant and the map triangular.

Otherwise x,p are algebraically independent; the field C(x,y) is a finite separable extension of C(x,p). The commuting derivations ∂_x,∂_p on the latter extend uniquely to the former and still commute (their commutator is a derivation zero on the base, hence zero by separability). In these coordinates set X=x+t p, Y=y+Σ t^i b_i. The original Jacobian one becomes

Y_p−t Y_x = y_p.

Equating coefficients:

∂_p b₁=∂_x y,
∂_p b_i=∂_x b_{i−1} (2≤i≤d),
∂_x b_d=0.

Commuting derivatives gives ∂_x^{d+1} y = ∂_p^d ∂_x b_d=0.

On a generic irreducible component of a p-fiber, ∂_x is differentiation along x. Because the kernel of this derivation on its characteristic-zero function field over C consists of constants, repeated integration proves y is a polynomial in x of degree ≤d on that curve. More explicitly, ∂_x^d y is constant, subtract its multiple of x^d/d!, then descend. The curve is the entire graph of that polynomial. Different p-fibers are disjoint, so over C any two such graph polynomials must differ by a nonzero constant. All generic components, comparing via a distinct value if needed, share a common nonconstant part P(x). Consequently p=f(h) for the polynomial coordinate h=y−P(x).

Conjugate by (x,y)↔(x,h). In these coordinates G_t has X=x+t f(h); substitute x=X−t f(h) into its second coordinate H. The resulting polynomial Ĥ(X,h,t) satisfies ∂_h Ĥ=1 by Jacobian one after composition with the elementary inverse of X=x+t f(h). Thus Ĥ=h+R_t(X), for a polynomial R_t. G_t is the composition of two triangular elementary maps in the common polynomial coordinate system. This concludes the proof.

The recurrence is a genuine finite-order analogue of the continuous-to-discrete bridge: a finite chain in t becomes a vanishing ordinary higher derivative along each generic fiber; disjointness turns these locally integrated curves into one global coordinate.

## Grading extension and exact census

As before, let the degree-collision weights be nonnegative integers and agree across surviving terms in each bucket after directional zero peeling. Require every layer without the VERTICAL flag to have weight 0 or 1, and at least one layer positive. The zero-weight submap has ≤4 layers and is invertible; after composing its inverse, the first component is x+t p, so the theorem applies. Zero-weight layers need not exist: when all weights are positive the zero-weight submap is identity.

From the 398 unresolved named cases in 095:
1. Enumerate weights 0..16 on vertical layers and 0..1 otherwise, with at least one zero and some nonvertical layer weight1. This gives 28 more cases (minimum degree3:22, degree4:6), closing two charts.
2. On those remaining, enumerate strictly positive weights 1..16 on vertical layers and exactly1 otherwise. This gives 50 additional cases (minimum degree2:36, degree3:14), closing another 22 charts.

| highest horizontal j | 095 remaining | new closed | remaining |
|---:|---:|---:|---:|
|2|15|15|0|
|3|75|43|32|
|4|308|20|288|
|total|398|78|320|

**290 rank-three five-layer charts remain**, with 320 named cases. Every j≤2 case is now settled. The search bound16 is only a sufficient grading search, not a completeness claim for all higher weights. The actual successful weights found have maximum4.

For reproducibility, initialize the directional closure as in 094 and enumerate the Cartesian product of the listed weight ranges, rejecting if any surviving bucket contains expressions of unequal total weight. Tally minimum largest weight per successful case and remove a chart only if all its named cases close. This exact hosted integer enumeration requires no coefficient solving.

## Connections

The previous Pythagorean triangle/tetrahedron operation completion now extends to an arbitrary derivative ladder; a fixed t-pencil is an exact analog of the old Gilbreath triangular difference recursion. The fiber disjointness condition recalls Nemenyi's isothermal curve separation, and the Ferrers zero peeling supplies the required graded sparse support. The peer's signed shore partition reminds us that knowing one coordinate's degree in the auxiliary parameter is already decisive, even if the other is unbounded. No assertion about arbitrary planar Keller maps follows without such a grading.
