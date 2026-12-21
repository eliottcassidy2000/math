# The ramified triangular clock at modulus 3 has ordinary Aut height three

The [unramified theorem](https://github.com/eliottcassidy2000/math/blob/b7ec9600288f9f648f001f10d5078f01d16c603a/research/hardy-triangular-mixed-even-odd-ordinary-aut-height.md) leaves out 3. At the first ramified modulus the tower is genuinely taller:
```
|A|=54  →  |Aut(A)|=108  →  |Aut²(A)|=216  →  |Aut³(A)|=432.
```
The last group is complete. This is only the modulus-3 seed, not a theorem for higher powers of 3 or a finite-table halting reduction.

## The first automorphism group is a Heisenberg group with a diagonal action

Let R=F₃[π]/(π²), π=2ζ−1, so ζ=(1+π)/2 and ζ−1 is a unit. The seed A=R_add⋊⟨ζ⟩ has rotation of order six and A′=R_add. An automorphism restricts on translations to an additive map commuting with multiplication by ζ up to inversion, hence a unit multiplier up to conjugation π↦−π. A cocycle on the rotation is principal because ζ−1 is invertible. Thus B=Aut(A)=R_add⋊(R^×⋊⟨κ⟩). Acting on affine coordinates (1,x,y) with x+yπ, B is exactly the lower triangular matrices of the form
```
[1 0 0; x u 0; y w v],   u,v∈{±1}, x,y,w∈F₃.
```
The unitriangular part P is the order-27 exponent-three Heisenberg group. On V=P/Z(P) the diagonal matrices act as all independent signs in the two simple-root coordinates: write this subgroup as D≤GL₂(3), |D|=4. Thus B=P⋊D. The higher stages should retain P rather than assume the original 9-element translations stay characteristic.

## A normalizer rule for these Heisenberg extensions

For any D≤L≤GL₂(3) with L a 2-group, write G_L=P⋊L, using the following canonical action. Model P on V×F₃ with product (v,z)(v',z')=(v+v',z+z'+det(v,v')/2). A matrix T acts by (v,z)↦(Tv,det(T)z). Every automorphism of P is such a lift composed with an inner automorphism: one acting trivially on V fixes the commutator generator, and its remaining central displacement is a linear functional on V, realized by inner conjugation from the nondegenerate determinant pairing.

The group P is the unique Sylow 3-subgroup in G_L, hence characteristic. Restriction of Aut(G_L) to P normalizes the conjugation image Inn(P)⋊L and therefore projects to N_GL₂(3)(L). Each matrix in that normalizer extends by the displayed action and conjugation on L. To describe the kernel of this projection after removing inner automorphisms from P, assume an automorphism fixes P pointwise. On any l∈L its image can differ from l only by an element of C_G(P)=Z(P): an action inducing the identity on V forces the L part to be trivial, and the remaining P element must be central. These displacements are a cocycle L→Z(P). Averaging over the 2-group L in characteristic 3 makes it principal, hence conjugation by an element of Z(P). Since D contains a determinant −1 matrix, no nonzero element of Z(P) survives in the center of G_L. Thus, compatibly with the canonical copy of G_L,
```
Aut(G_L) = P⋊N_GL₂(3)(L).
```

## Three linear rungs

The normalizer of D is the signed monomial group M of order eight, since D’s two distinct simultaneous eigenspaces must be permuted. The normalizer of M contains the Hadamard matrix [1 1; 1 −1], which swaps the coordinate sign reflection with the transposition, is not monomial, and squares to −I in M. Thus it generates a subgroup S of order 16 together with M. It is not all of GL₂(3): conjugating the first coordinate sign reflection by the shear [1 1; 0 1] gives a nonmonomial matrix. Since |GL₂(3)|=48 and its normalizer contains M and an element outside it, the normalizer has order 16. Finally S is a Sylow 2-subgroup of GL₂(3) and self-normalizing. If it were normal the quotient would have order three; a nontrivial order-three shear lies in the commutator subgroup (conjugate it to its inverse by a coordinate sign reflection), which is impossible in such a quotient. The only proper divisor of 48 divisible by 16 is 16. The stated tower follows.

Ramification changes what is characteristic: the Heisenberg 3-core, not the two original translation coordinates, supports the continuation. The first extra symmetry is a swap of the two simple-root lines; the second is a Hadamard change from coordinate to diagonal lines. Neither is the independent CRT conjugation from the unramified clocks.
