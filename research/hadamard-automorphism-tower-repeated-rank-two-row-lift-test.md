# Recover the repeated-rank center action from one marked test vector

The [corrected kernel calculation](automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) distinguishes Z=ker j₁, of rank seven in the four-affine-factor model, from W=Z^G=⟨u,z⟩, of rank two. The initial version of this note used W in place of Z and is superseded. Here the full Z gives a stronger *deterministic* test: a candidate middle automorphism has at most one action on Z, and it can be read without enumerating or solving for a matrix on Z.

Put G=M₁, E=C/Z≅im j₁, and L=ker ρ_Z ∩ ker ρ_E. For a proposed η∈Aut(G) preserving im j₁ let B be the induced isomorphism on E. Check η(L)=L (necessary), and choose a section E→C giving action matrices
```
g(w,e)=(ρ_Z(g)w+J_g e, ρ_E(g)e).
```
For g∈L, J_g is section-independent. The corrected seam calculation proves that for any nonzero v∈V⊂E^G the displacements J_g v span Z. In fact use the named V→T, V→u and V→z shears with a covector taking v to 1. Choose g_i in L so that b_i=J_{g_i}v is a basis of Z. A lift has no freedom to choose its center action A: its only possible columns are
```
A(b_i)=J_{η(g_i)} Bv.
```
All reads use the same physical v. If the columns are dependent, reject. Otherwise check Aρ_Z(g)=ρ_Z(η(g))A on generators (and B's corresponding equivariance, automatic from equivariance of j₁). The intrinsic seam fixes x on E and z on Z, so the z basis read may be replaced by the forced A(z)=z, provided the remaining exact tests are still made.

For clarity, there are two independent linear obstructions. First, L is normal, and restriction gives a section-free displacement map
```
D : L_ab/2L_ab ⊗ E → Z,  [g]⊗e ↦ J_g e.
```
It is surjective, even on the slice at v. The *full* L-test says ker D is preserved by η_L⊗B. Indeed preservation gives a unique induced A, necessarily the one read above. Equivalently one can test A J_g = J_{η(g)} B on generators of L. This is the integral-register idea in a purely binary model: matching separate ranks does not test preservation of the joint relation space.

Second, once A and B intertwine, put R_g=A J_g−J_{η(g)}B and identify its coefficient space with Hom(E,Z) by right multiplication by ρ_E(g)⁻¹. The resulting map c_g=R_gρ_E(g)⁻¹ is a cocycle for g·f=ρ_Z(η(g)) f ρ_E(g)⁻¹. If the full L-test passes, c_g vanishes on L, and this cocycle factors through G/L (L acts trivially on its coefficients). The last and exact test is whether this factored cocycle is a coboundary. Solve the equations on generators of G/L, using any representatives:
```
f ρ_E(g) − ρ_Z(η(g)) f = −R_g.
```
If solvable then d(w,e)=(Aw+f(e),Be) is invertible, intertwines the action, and obeys ηj₁=j₁d. Conversely any lift satisfies these equations. The answer is therefore zero lifts or exactly 2^(2m+2), by the corrected identity-fiber computation. This does not classify all middle η or prove a recurrence for the tower.

The two stages have different roles: one marked vector reads the entire transport on the hidden center, the full tensor relation test checks it uniformly on the local displacement bank, and the quotient coboundary is the remaining gluing condition.
