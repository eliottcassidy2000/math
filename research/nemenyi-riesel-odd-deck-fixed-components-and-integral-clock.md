# A nonprimitive odd clock has exact fixed-component torsion

Let X→B be a connected free cyclic cover of odd degree d over a complex genus-two curve, with deck generator σ and connected norm kernel P. The [marked reflection calculation](https://github.com/eliottcassidy2000/math/blob/62613945e149c855a6b7db5d01e2c8492b0f0055/research/cauchy-riesel-odd-clock-integral-prym-and-nonprimitive-axes.md) gives the dimension defect for separation k. The deck fixed locus has an additional integral invariant: for g=gcd(k,d),
```
dim ker(1−σ^k)^0 = g−1,
π₀ ker(1−σ^k) ≅ (Z/(d/g)Z)^2.
```
Moreover the full deck fixed mark ker(1−σ) equals the kernel of the inherited Prym polarization. Its map onto the component group above is reduction from modulus d to d/g in both coordinates. The lifted hyperelliptic reflection acts on each component group by inversion. In particular the nine-clock at separation three has a two-dimensional connected fixed part and **nine components**, not just a lost reflection-axis dimension.

## The integral module before taking fixed points

Put R=Z[C_d] and I=ker(augmentation:R→Z). Choose the two handle pairs a,b and c,e on B so the covering monodromy sends a to σ and the other three to 1. This is possible by choosing a primitive lift of the surjective homology character, completing to a symplectic basis, and realizing it by a marking of the surface. For a primitive lift, choose representatives of three coordinates (ensuring nonzero gcd) and adjust the fourth by multiples of d to avoid each prime of that gcd not dividing d; primitivity modulo d handles the rest.

Use the single-vertex surface cell structure with face [a,b][c,e]. In the lifted chain complex the degree-one boundary is multiplication by σ−1 on the a-coordinate alone; the degree-two boundary is multiplication by σ−1 into the b-coordinate alone (this follows by traversing the two commutators). Thus
```
H₁(X,Z) ≅ Z·(1+σ+⋯+σ^(d−1))a ⊕ (R/(σ−1)R)b ⊕ Rc ⊕ Re.
```
The pushforward of cycles applies augmentation in each coordinate, so its kernel is Ic⊕Ie. The lattice of the identity component of the norm kernel is exactly the kernel of this map on integral homology. Hence H₁(P,Z)≅I² as an integral deck module, not merely as a rational representation.

## Components, and what happens to the polarization mark

For an endomorphism of a complex torus, the component group of its kernel is the torsion of the lattice cokernel: lift points to the vector space and quotient the lattice intersection with the image by the image of the lattice. Here use the exact sequence
```
0 → (1−σ^k)R/(1−σ^k)I → I/(1−σ^k)I → I/(1−σ^k)R → 0 .
```
The last group is free of rank g−1: sum coefficients over each of the g deck cycles; the g sums must total zero, and their common kernel is exactly (1−σ^k)R. The first group is R/(I+R^(σ^k)); invariants have augmentations precisely multiples of d/g, by taking one orbit sum. This first group is cyclic of order d/g. Taking two copies gives the formula for components. The free rank 2(g−1) gives the complex dimension g−1.

At k=1 this fixed set has order d². In primitive reflection coordinates (u,v) with factors i and σi, put T=i†σi. Deck rotation and reflection act by
```
σ(u,v)=(-v,u+Tv),       τ(u,v)=(u+Tv,-v).
```
For the first formula use (σ+σ⁻¹)i=iT; for the second use τi=i and τσ=σ⁻¹τ. The polarization kernel is the anti-diagonal with Tu=2u, so σ fixes it and τ inverts it. Its order d² gives equality with the full deck fixed set. For general k, a lattice displacement (1−σ)b for a deck-fixed point becomes (1−σ^k)b for its image in the latter component group. Under the orbit-sum presentation this sends the augmentation of b modulo d to the same augmentation modulo d/g, proving the exact surjection and the reflection action.

This is an integral invariant of the marked complex cover. It gives no new arithmetic or graph realization of a nine-clock and does not establish a Riesel covering.
