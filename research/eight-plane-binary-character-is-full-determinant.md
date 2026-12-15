# The binary character equals the full integral determinant on every loop

[Shannon's local proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797361676513869) matched the character to the integral determinant on meridians with isolated singularities. There is no need to classify or generate discriminant meridians: the equality holds for **every** isometry of the fiber lattice preserving the binary norm image, and hence on the entire geometric monodromy of the smooth free net.

## Integral comparison lemma

Let L₂ be an even unimodular Z₂-lattice and V=L₂/2L₂ with q(x)=(x,x)/2 mod 2. Suppose N⊂V is totally singular, and N^⊥/N is a hyperbolic plane. Then every g∈O(L₂) preserving N mod 2 has determinant +1 if it fixes the two isotropic lines of that plane, and determinant −1 if it swaps them.

First, an isometry reducing to the identity has determinant +1. Write g=I+2A in an integral basis with Gram matrix G. For each basis vector z, preservation of the exact half-square gives
```
0 = q_Z2(z+2Az)−q_Z2(z) = 2(z,Az)+4q_Z2(Az).
```
Thus G A has zero diagonal mod 2. Preservation of pairings gives G A symmetric mod 2, hence alternating. The reduction of G⁻¹ is alternating as well (the inverse to a nonsingular alternating pairing). Therefore tr A=tr(G⁻¹·GA)=0 mod 2: pair the off-diagonal entries in the trace sum and the diagonal contributes zero. Now det(I+2A)≡1+2 tr A≡1 mod 4, so det(g)=+1.

Next a finite isometry stabilizing a maximal totally singular subspace M of V lifts to determinant +1. Choose a mod-two hyperbolic basis with M as its first half. This lifts to an integral hyperbolic basis preserving the given reductions: in each pair x,y, first solve q_Z2(x+t y)=0 for an even t by Hensel using the unit (x,y); scale y to pair to 1; then replace y by y−q_Z2(y)x, retaining its reduction. Pass to the integral orthogonal complement and repeat (all projections subtracted from subsequent vectors are even). The stabilizer of M in that basis over F₂ has a block diagonal factor diag(A,A^(−t)) and an upper shear whose matrix is alternating. Lift A invertibly to Z₂ and the alternate shear to a skew-symmetric matrix with zero diagonal. Both give exact integral isometries of determinant +1. The kernel calculation then assigns +1 to every lift of the given finite isometry.

Finally the two isotropic lines in N^⊥/N pull back to the two maximal totally singular extensions of N. Thus fixing them implies determinant +1. For the other case take a lift a∈L₂ of a vector in N^⊥ whose quotient is the unique anisotropic vector. Its exact half-square is a unit. Reflection in a is consequently integral over Z₂, acts trivially on N mod 2, swaps the two isotropic extensions, and has determinant −1. Multiplying by this reflection reduces to the fixing case.

## Apply in the actual net

Use the [binary descent plane](https://github.com/eliottcassidy2000/math/blob/2a712e19c0c10257534bffc35ad322ee226aa1f2/research/hodge-eight-plane-mod-two-descent-transgression.md) and [its hyperbolic quadratic refinement and marked anisotropic line](https://github.com/eliottcassidy2000/math/blob/1a1e8b7345011406912182e4dd83b092f823034c/research/eight-plane-fixed-node-binary-monodromy-detector.md). Here N=im(1+τ) is totally singular, and all geometric monodromy preserves it because the sign involution is defined on the whole family. Completing the intersection lattice at 2 preserves its determinant sign. Thus the binary permutation of the two isotropic lines is exactly det on full integral H² for every geometric loop, not just those isolated local variations whose determinants we can count. In particular the discriminant action (trivial on the exhibited [single root reflection](https://github.com/eliottcassidy2000/math/blob/2857a8c403b7f154a3e1d30dafeab8551fcbc22b/research/eight-plane-marked-root-normal-form-with-boundary.md)) is not a substitute for this determinant. This identifies the two characters, but by itself neither gives a defining polynomial for their cover of the parameter plane nor a residue correspondence.
