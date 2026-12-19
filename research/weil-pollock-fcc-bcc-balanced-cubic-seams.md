# The FCC/BCC cubic seam in balanced Pollock sums

**Proved:** the four-slot center records a norm and a signed product in the two dual solid lattices. The product opens every residue modulo the tetrahedral center modulus, in five positive slots at each center c≥5. Coverage of the positive integers does not follow.

## The two solids are dual charts, not interchangeable parity filters

Use the archived [cubic parity and the two Voronoi solids](https://github.com/eliottcassidy2000/math/blob/62b8a5545b174ef91b54e47098e79a9c761b9727/research/weil-cubic-parity-voronoi-petersen-and-tournament-deletion.md), the [Berggren tetrahedral ports](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/tetrahedral-face-xor-petersen-pentagon-books.md), and the [same-center paired Pollock obstruction](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/hardy-pollock-dyadic-same-center-obstructions-and-mixed-centers.md).

For four offsets x with sum zero, take u=x₁+x₂, v=x₁+x₃, w=x₁+x₄. The inverse is half of
(u+v+w, u−v−w, −u+v−w, −u−v+w).
Thus Q=Σxᵢ²=u²+v²+w² and Σxᵢ³=3uvw. Integral offsets are exactly the FCC lattice u+v+w even, the lattice of the rhombic dodecahedron. If instead four integer indices have sum m and are centered at their actual mean m/4, the projected integer lattice maps to FCC's dual, the scaled BCC lattice Z³ ∪ (Z+½)³ of the truncated octahedron. Indeed U=2u=2(n₁+n₂)−m, and likewise V,W; they have common parity and U+V+W≡−m mod 4. Conversely those conditions make every nᵢ=(m±U±V±W)/4 integral for the four sign rows above. The glue quotient is cyclic of order four: the class is m mod 4 and every class occurs. This is also the projection of Z⁴ dual to its sum-zero integer sublattice. Keeping just the common-parity bit merges two distinct glue classes on each side.

The product is invariant under permuting the four slots, because it is one-third their cubic moment. The matched pair chart is exactly uvw=0, not just a subset: one zero pair sum forces the complementary pair to sum to zero too. A slot reflection x↦−x preserves Q and flips the product.

## Exact positive-slot bridge

Write T(n)=n(n+1)(n+2)/6 and O(n)=(2n³+n)/3. For c integral and c+xᵢ≥1, the four skewed slots plus one fixed center give
`T(c)+ΣT(c+xᵢ)=5T(c)+((c+1)Q+uvw)/2.`
The same four slots plus three fixed centers give
`3O(c)+ΣO(c+xᵢ)=7O(c)+2cQ+2uvw.`
Both are Taylor identities, with the linear term canceled. Q is even in FCC. Pairing fixes the tetrahedral excess to 0 mod c+1, whereas (u,v,w)=(1,1,2r) gives offsets (r+1,−r,−r,r−1) and excess (c+1)(1+2r²)+r. Choose a least-absolute representative r to cover every residue with positive indices for c≥5. This also gives octahedral excess 4c(1+2r²)+4r; taking least-absolute representatives mod c covers every multiple of 4 mod 4c for c≥3. The smallest nonzero skew norm is 6: a full-support FCC vector has at least one nonzero even coordinate, and equality requires absolute coordinates 1,1,2. Its tetrahedral residue displacement is ±1. At c=5 the positive five-slot witness (7,4,4,5,5) sums to 194, one above 5T(5)+3·6, unreachable by the paired chart at that same center.

A primitive Pythagorean triple (a,b,h), including every node of the Berggren tree, has two odd coordinates and one even, hence sits in FCC. Use (u,v,w)=(a,b,h): Q=2h² and the tetrahedral excess is (c+1)h²+abh/2, with all slots positive for large enough c. The axis vector (0,0,h) is not in FCC for primitive h odd, so Pythagoras in this integral four-slot chart does *not* let us replace the triple by the axis. For (3,4,5), the offsets are (6,−3,−2,−1) and the displaced residue is 30 mod c+1. The octahedral displacement is four times abh. The dual BCC glue explains the missing axis: an odd integral axis lies in the class m≡2, not the integral-center class m≡0.

## Exact magnitude limitation and replay

For any nonnegative indices in the integral-center chart, xᵢ≥−c, so Σxᵢ³≥−cQ. Thus tetrahedral excess Δ≥(2c+3)Q/6. A window 0≤Δ≤B(c+1) uses only Q<3B for B>0 (or Q=0 at B=0), hence at most (2⌊√(3B)⌋+1)³ targets at that center, independent of c. This is actual sparsity in a growing magnitude window despite full residue coverage without the window. It does not bound sums with other centers, without the fixed slot, or with unbalanced indices. Brady's [seven-octahedra theorem](https://academic.oup.com/jlms/article-abstract/93/1/244/2459335) separately gives coverage beyond exp(10⁷); the present chart does not settle the remaining finite interval or the five-tetrahedral conjecture.

Exact integer replay: 18,552 FCC center/triple identity and bound checks (coordinates from −12 through 12, centers 0,6,18,22, nonnegative indices), 6,561 dual glue checks (four indices 0 through 8), and 20,384 least-residue positive-slot tests (centers 5 through 200, counting both representatives of a tie).
