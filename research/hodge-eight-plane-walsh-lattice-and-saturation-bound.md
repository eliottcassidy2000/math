# Eight-plane Walsh lattice, including the odd sector

The [even-plane projector](hodge-eight-planes-primitive-cube-lattice.md) is one block of a full cube calculation for the eight marked planes of the [contact arrangement](https://github.com/hodge-computer/sextics/blob/main/data/eight-plane-configuration/why.md). Let P_s denote their classes for s∈{±1}³, let H=h², and use (21,−4,1,0) for the intersection numbers at sign distances 0,1,2,3.

On the eight plane generators, the character of any subset J⊆{0,1,2} is an eigenvector of the intersection matrix, with eigenvalue
```
21 − 4(3−2k) + ((3−2k)²−3)/2,   k=|J|.
```
This follows by summing the signs over each distance shell: distance one contributes the sum of the three coordinate signs for the character, and distance two contributes their pair sum. The eigenvalues for k=0,1,2,3 are 12,16,24,36 with multiplicities 1,3,3,1. All eight plane classes are independent. The global involution acts by (−1)^k on these character rows. The hyperplane-square class pairs as 1 with each plane and has square 6, so only the constant Walsh row couples to it. With W=Σ_s P_s, the integral primitive constant row is 3W−4H, of square 768. In particular the ninth class H is independent of the plane span: its squared projection into that span is 8/12=2/3, not 6.

## Integral discriminants and prime support

Let L be the rank-nine lattice generated integrally by H and the eight planes. The exact determinant, with its given integral basis, is
```
det L = (6−2/3) · 12·16³·24³·36 = 2^29·3^5.
```
The integral map x↦⟨x,H⟩ is surjective, since every P_s pairs to 1. Its primitive kernel L_0 has rank eight and determinant 6 det L=2^30·3^6. To see the factor 6, use a basis of the kernel extended by any vector pairing to 1. The orthogonal projection of that last vector to the H line is H/6, of square 1/6; take the Schur complement. At any prime outside {2,3}, both these lattices are unimodular over Z_p and hence already saturated in any integral cohomology lattice containing them. At 2 and 3 this calculation only bounds any saturation index: its square must divide the computed determinant. It does not identify which overlattice occurs.

Choosing representatives s_0=+1 gives four anti-invariant pair differences P_s−P_−s. On their rank-four integral lattice the Gram eigenvalues are 32 three times and 72 once, by the character calculation and the fact that opposite differences have squared Euclidean coefficient length 2. The even and odd sectors are orthogonal. These calculations provide exact signed comparison data for both sectors; they do not give any nonzero (3,1) image. The [target source](https://github.com/hodge-computer/sextics/blob/main/data/eight-plane-configuration/instance.rec) remains open. No external submission.
