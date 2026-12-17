# The even midpoint obstructs local chains, not the global cycle register

The [carried-retraction result](https://github.com/eliottcassidy2000/abstract-structures/blob/726c1e09f6776608d1c0e2746bed65c5b9216bb4/concepts/exact-vs-noisy-traces/golden-geodesic-coherent-refinement-and-midpoint-obstruction.md) distinguishes odd and even refinement for a reverse map defined on every simplex. An even midpoint fixed by an endpoint swap rules out such a carried augmented chain retraction over F₂. But for **the cycle register itself**, where only an existing even-edge word is an input, there *is* a retraction equivariant under the full inherited icosahedral symmetry, for **every** refinement factor k. It preserves the projective sheet bit and retains exactly the same number of local detail directions. There is no contradiction: the map need not extend to a carried map on vertices and edges.

Let Q_f be the projective mesh in [Gurwell's preprint](https://zenodo.org/records/25079272), and S its binary subdivision map to Q_kf. Write Z and B for the 1-cycle and 1-boundary spaces. On face chains, define a symmetric trace T: for each old face, sum the coefficients on its **three outer corner triangles** in the descendant mesh. If k=1 use the single old face once. Each triangle is named by the old corner it meets; arbitrary symmetry permutes those three choices. This makes T equivariant on the antipodal quotient. Since all three chosen bits are the old bit on subdivision, TS=id. It sends the total fine fundamental face chain to the total old face chain.

By the cellular homology of the projective plane over F₂, the kernel of the face boundary map is exactly the span of the total face chain. Hence T defines a retraction P_B on the boundary register by

    P_B(∂b)=∂(Tb).

This is independent of b because T respects the total face chains. In particular P_B S=id on old boundaries, and P_B is equivariant. Now S is an isomorphism on H₁, the single sheet-change channel. Given a fine cycle y, choose any old cycle z with the same sheet bit, and set

    P_Z(y)=z+P_B(y+Sz).

The argument of P_B is a boundary. Choosing a different z changes it by an old boundary, and the two corrections cancel because P_B S=id. Thus this is canonical given T, independent of the choice of a sheet representative, and equivariant under all inherited mesh symmetries. It is a retraction on Z and preserves the sheet channel. The exact split is

    Z(Q_kf) = S Z(Q_f) ⊕ ker(P_B),
    dim ker(P_B) = 10 f²(k²−1).

The construction extends to any finite symmetry action permuting the refined old faces if each stabilizer has an odd orbit of available fine *faces*. In the geodesic mesh the outer corner orbit has size three. The relevant orbit test here is one dimension higher than the fixed midpoint: even if a midpoint has no odd orbit among possible **vertex** images, a **face** still has an odd collection of named reads.

## Coherence at all dyadic depths

For a dyadic ladder there is a stronger choice: read the **central** child triangle of each midpoint subdivision instead of summing corners. On a longer dyadic refinement the unique fine triangle containing the old centroid is its iterated central descendant. Indeed midpoint subdivision fixes the centroid as the centroid of the central child, and dyadic frequency never puts that centroid on a barycentric seam. Consequently the central trace at product frequency is exactly the composition of the single-step traces on face chains, boundaries and cycles. This yields simultaneous **full icosahedral equivariance and exact recursive coherence on cycle states** for 120→240→480→⋯, with the local augmented chain obstruction completely intact.

Corner traces supply full cycle equivariance for all k; their single-step composition need not equal a separately chosen corner trace at the product frequency. Dyadic centers are the stronger exact example.

## Why the distinction matters

The reverse need not be realizable by a carried physical gate acting on a single fine edge with bounded read radius; it is an equivariant linear map of valid registers. Nor does it change the paper's minimum-weight read and write claims. The construction explains why the symmetry failure cannot be diagnosed from a register’s homology alone: the domain of the proposed inverse and the dimension in which one asks for a local representative must be stated.

Archive cross-links: the [two-grid curvature seam](https://github.com/eliottcassidy2000/abstract-structures/blob/eb28defbcb43ce7a6b6a7ebe8771396d3154d227/abstract-concepts/golden-geodesic-two-grid-curvature-fractal-seam.md) already separates face charge from the one-sided global register; the [three-plus-one integer recursion](https://github.com/eliottcassidy2000/math/blob/44f8697a22781c913dbb498bb60e61b85cdc88d4/research/geodesic-three-plus-one-fractal-balanced-charge-energy.md) singles out the same central address for a different observable; and the [October fivefold boundary mode](https://github.com/eliottcassidy2000/math/blob/b6f5132fef41f37535a65d4ff2c69369eccf72f8/05-knowledge/results/fivefold_boundary_20261018g.md) is the older motivation for keeping the actual marked boundary map rather than just the register dimension.
