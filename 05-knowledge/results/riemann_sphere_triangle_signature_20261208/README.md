# Three curvatures on one Riemann sphere

Builds on [the 2–3–5 pentagon and 2–3–7 Fano doubling](../235_237_prime_roles_20261208/README.md), [Petersen's flat competitor and the 5–6–7 refinement](../petersen_3_5_15_flat_and_spc_20261208/README.md), [the harmonic-square Berggren chart](../petersen_berggren_89_chambers_20261208/README.md), and the older [sphere octahedron of marked symmetry points](https://github.com/eliottcassidy2000/math/commit/84a158352c2cc537e42afbdb45160607e436cad2) and [deficit 1/42](https://github.com/eliottcassidy2000/math/commit/bff285e6cbf313584bd3b7d8f7ae79bf4b3d7372).

## One pair of Mobius matrices and its marked mirror

Let t=2 cos(π/n), c=(t²−3)/4, a=(1−it)/2, and take
   A=diag(i,−i),   B=[[a,1],[c,conj(a)]],   H=diag(−c,1).
Both matrices have determinant 1, preserve the Hermitian form H, and have traces 0,1; their product has trace t. The determinant relation is |a|²−c=1. Thus projective orders of A,B,AB are 2,3,n for finite n≥5. These traces and the form give the marked two-generator Coxeter-triangle picture (orientation-preserving subgroup); the explicit metric below does not require assuming a presentation for some other n.

In the affine chart [z:1] the metric |dz|²/(1−c|z|²)² is invariant on the component where H is positive. Transformation of H cancels the derivative's absolute square. Its Gauss curvature is −4c: for the log conformal factor −log(1−c|z|²), the flat Laplacian is 4c/(1−c|z|²)². Therefore:
* n=5: H is definite. The metric extends over ∞ to the entire sphere. The mirror defined by H-orthogonal lines has no fixed points (an antipodal involution).
* n=6: H has rank one; its kernel is exactly ∞. The finite chart has flat metric and the action is affine.
* n=7: H is indefinite, its null lines form the circle |z|=1/√c, and the inside is a hyperbolic disk. The orthogonality mirror fixes the circle pointwise.

For c≠0 the mirror is z↦1/(c conj(z)). At c=0 its underlying Hermitian polar relation is still meaningful, but degenerates: lines [z:1] and [w:1] can no longer be orthogonal to one another, and ∞ is orthogonal to every line. Thus it is not an involution there. This is a precise version of a fourth marked coordinate surviving as an exceptional point rather than becoming another regular region. It is also a concrete case where asking for a quotient at a vanishing denominator without retaining the chart erases geometry.

The spherical excess/flat/hyperbolic deficit is measured by χ_orb=1/2+1/3+1/n−1=(6−n)/(6n), namely +1/30,0,−1/42. It and the invariant form have the same transition, with different normalizations.

## At the flat boundary, trace forgets translation

Fricke’s identity gives tr[A,B]=t²−1=2+4c. At n=6 it says 2, but this does not say identity. Scale the finite coordinate so B(z)=ωz+1 with ω a primitive cube root and A(z)=−z. Then [A,B](z)=z−2. The diagonal model B₀(z)=ωz instead has identity commutator, while all word traces of the lifted matrices agree: upper triangular products only read their diagonal in a trace. This is the geometric counterpart to keeping centers in the earlier [mod-19 carry](../factorization_9_4_hexagon_19_20261208/README.md). A measurable observable that separates them is the displacement of a marked finite point.

A second, distinct boundary is n=∞, t=2, c=1/4. Now AB, not the commutator, has trace two and is a nonidentity parabolic. This is the modular cusp of the hyperbolic (2,3,∞) group, not the flat n=6 case. See [Goldman's trace coordinates](https://doi.org/10.4171/055-1/16).

## Three senses in which a fourth object is actually present

1. Common projective carrier. All three actions sit in PSL2(C) on CP¹, with the spherical metric covering the carrier, the flat metric leaving one point out, and the hyperbolic metric selecting a disk. The complex sphere is not a fourth constant-curvature sign.
2. Four real homogeneous coordinates. A Hermitian matrix [[u+z,x+iy],[x−iy,u−z]] has determinant u²−x²−y²−z². Positive definite rays give H³ in the projective ball model, and nonzero positive rank-one rays give its ideal boundary CP¹, via [v]↦[vv*]. In this Lorentz model hyperplane sections with timelike, null, and spacelike normals give round geodesic spheres, horospheres, and equidistant surfaces (a totally geodesic plane at zero offset). These carry respectively positive, zero, and negative intrinsic curvature. The corresponding Riemann sphere is genuinely the common boundary of the three-dimensional picture, not another surface metric competing with the three.
3. Three marks plus a fourth. Mobius transformations normalize any three distinct points to 0,1,∞; a fourth point then has a cross-ratio, and cannot be recovered from the first three. The familiar fourth mark −1 produces the harmonic orbit {−1,2,1/2}, the same orbit as the ideal Berggren square whose cross-ratio is 2. This identification is projective, independent of whether the surrounding tessellation is spherical or hyperbolic. It gives a separate, literal “3+1”: normalization versus remaining relative position.

## The same sphere as quotient, with different covering sheets

For the principal modular covers X(n)→X(1)=CP¹, the common branch values in j-coordinates are 1728,0,∞, of indices 2,3,n. This follows from the two stabilizers of the modular group and the cusp width n. The quotient group is SL2(Z/n)/{±I}; the orders at n=5,6,7 are 60,72,168 (at n=6 compute 6·24/2 by CRT). Riemann–Hurwitz gives 2−2g=D(6−n)/(6n), hence g=0,1,3. The genus-three cover is the [Klein quartic](https://arxiv.org/abs/math/0508174). Here “the sphere behind the three” is the common *quotient*, rather than the carrier in section 1.

The compact Euclidean cover has two different levels: the minimal ordinary torus in the prior (2,3,6) ledger has index 6, while the congruence torus X(6) has index 72. The orientation-preserving Euclidean triangle group has translation lattice Z[ω] and rotation quotient of order six. A torsion-free normal subgroup lies in the translations (a nontrivial Euclidean rotation component gives a finite-order motion) and its sublattice is invariant under multiplication by ω, hence an Eisenstein ideal. At index 72 the sublattice has index 12 in the minimal translation lattice, and is the ideal 2(1−ω)Z[ω] up to scaling of that chart. Indeed 2 is inert and 3 ramifies, so this is the unique ideal of norm 12. Thus X(6) is a twelvefold unramified translation cover of the minimal torus, both equianharmonic, not twelve different curvature states.
