# The sixth rotation rung is centerless but not complete

For the minimal-field perfect-rotation seed with p≥5, e=3, T=4, [Euler's calculation](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/euler-shortest-tall-borderline-sixth-centerless.md) identifies rung 6 as the first centerless one. We show it has a projective nonscalar outer symmetry. In particular **the first complete rung is at least 7**. This does not yet show rung 7 is complete.

## The slope plane is a trivial two-dimensional module for the automorphisms of the fifth complement

By [the fifth-center determinant calculation](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/euler-borderline-fifth-center-seam-determinant.md) and the decomposition used in the sixth-center calculation, the fifth rung is C_p×B with B=J×B′ centerless. The complete directly indecomposable J has (J_ab)_p ≅ C_(p²)² by [the ramp and two-slope calculation](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/automorphism-tower-perfect-rotation-fourth-ramp-and-third-center.md). The large simple group S=PSL_(p³)(F_q) is a composition factor of J and is not a factor of B′. Indeed B′ is the product of AGL₂(Z/p²) and the determinant kernel companion D₀. The latter is a direct factor of M⋊P, where M is a p-group and the block group P has only one possible nonabelian simple composition factor, PSL₂(F_p), by reduction mod p. Consequently J is a characteristic direct factor of B, and its direct complement is characteristic as its centralizer.

For clarity, characteristicity here follows from the elementary decomposition argument for centerless finite groups. Project the images under an automorphism of every directly indecomposable factor onto any original directly indecomposable factor. The projected subgroups are normal, commute pairwise and generate that target. Their intersections are central, so exactly one projected subgroup is nontrivial. Each source must appear in some target, by injectivity, and there are equally many. Thus the factors are permuted, and the exclusive composition factor pins J. Since J is complete, Aut(B) acts trivially on J_ab. The decomposition induces an Aut(B)-invariant splitting
\[
 W=\operatorname{Hom}(B_{\rm ab},\mathbf F_p)=W_J\oplus W',\qquad W_J\cong\mathbf F_p^2,
\]
with the action on W_J trivial.

## An explicit outer automorphism of rung six

Every automorphism of B×C_p has a unique shear plus diagonal form, so
\[
 G_6=W\rtimes(\operatorname{Aut}(B)\times\mathbf F_p^\times).
\]
The scalar acts uniformly on all W, and Aut(B) acts by precomposition. Any matrix in GL(W_J) extended by identity on W′ commutes with this diagonal action, so extending it by identity on the diagonal group gives an actual automorphism of G₆. On the other hand every inner automorphism of G₆ restricts on W_J to a scalar (the shear group W is abelian, Aut(B) acts trivially there, and the remaining factor is the common scalar). In particular any nonscalar matrix supplies a non-inner automorphism. As a quantitative version, the image of GL₂(F_p) in Out(G₆) has order at least |PGL₂(F_p)|=p(p²−1), since its kernel is contained in the scalar matrices. This does not claim that the whole projective group is the exact image; scalar matrices on this summand need not be inner on the rest of W.

Thus the next calculation is genuinely a full automorphism or normalizer problem. The first centerless test loses the scalar obstruction; the first complete test must additionally consume this two-slope matrix freedom. The argument also applies to any analogous split centerless-entry rung with a unique complete factor whose elementary p-abelianization has rank at least two.
