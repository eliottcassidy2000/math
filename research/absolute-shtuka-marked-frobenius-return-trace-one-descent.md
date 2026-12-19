# Marked Frobenius sections: full return is the only finite-unramified test

Let O=W(F_(p^e)), σ be coefficient Frobenius, and Φ an invertible σ-semilinear operator preserving all the named lattices involved. Read this as a finite local model, not an arithmetic Frobenius over Spec Z. Given a marked surjection q:W→J of finite free O-modules, equivariant for Φ, we ask for a section whose image stays in W. Both domain and range may carry nontrivial Φ. The same result applies over O/p^k.

**A Φ-equivariant O-linear section exists if and only if a Φ^e-equivariant O-linear section exists.** This works even for p|e. Put T(s)=Φ_W s Φ_J^(−1). T is σ-semilinear on Hom_O(J,W); it preserves the affine space of sections. If T^e(s)=s, choose c in O with Tr_(O/Z_p)(c)=1. Then
```
s* = Σ[i=0..e−1] σ^i(c) T^i(s)
```
is an integral section by the trace identity, and T cyclically permutes the summands, so s* is fixed. The trace-one coefficient exists because the finite residue extension is separable and its trace is onto; lift an element of nonzero trace and divide by its unit trace. The reverse implication is immediate. The same coefficient works at every precision. An ordinary average would divide by e and wrongly predict a wild-case obstruction.

## From return matrices to named grades

Suppose an integrally split flag family is equipped with the exact membership grades in a saturated priority filtration. For each grade take its canonical marked lift surjection from the simultaneous-membership lattice in the ambient step to the corresponding grade lattice. As in the [integral layer test](./absolute-shtuka-integral-lexicographic-layers-no-secondary-defect.md), lifting grade bases in these marked intersections preserves every named flag. An equivariant splitting here means a decomposition into stable grade sections, not an arbitrary invariant lattice that happens to admit some nonequivariant basis.

Test each section against the linear return Φ^e. In any marked integral reference splitting, its matrix at the section is block-upper-triangular with diagonal return matrices U on the kernel and V on the grade, and extension block X. A change of section by Y solves
```
U Y − Y V = −X.
```
This is one ordinary integral linear system on matrix entries. Smith elimination detects consistency, the least failing precision, and supplies a return-invariant section when one exists. The trace-one construction then yields a Φ-invariant section without moving the grade or changing its named image. If using the actual full-rank grade image (not its saturation) for a minimum-index marked repair, the identical descent applies to that image whenever it is Φ-stable, as it is for canonical graded images of jointly preserved lattices. It does not change index.

Finite precision carries the same before/after test: divisibility conditions on the Smith obstructions of the returned linear system apply exactly, not just after inverting p. If compatible sections are chosen for the return along the precision tower, using the one fixed trace coefficient keeps the descent compatible. This applies to a fixed unramified coefficient extension, not to gluing degrees or primes.

## Wild two-grade example

Let e=p and take Φ=Uσ on O², with U=[[1,1],[0,1]], marking the first line. An equivariant section of the quotient asks x−σ(x)=1. The return Φ^p has matrix [[1,p],[0,1]], so the section exists modulo p and fails modulo p². At modulus p the unweighted average cannot be used, but the trace-one average of a return section gives the genuine one-step section; at modulus p² the return Smith obstruction detects the failure exactly. Thus the wild case does have integral obstructions, but no *additional* obstruction beyond full return for the same marked extension.

This rephrases the local comparison in terms of a named matrix return. No cohomology theory, terminal height inequality, or global absolute shtuka is implied.
