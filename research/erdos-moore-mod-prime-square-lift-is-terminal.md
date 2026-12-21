# The square of the bad prime is the final Moore lift test

For a hypothetical degree-57 Moore graph, let A denote adjacency, λ∈{7,−8}, μ the other nonconstant eigenvalue, and p∈{3,5}. On the centered lattice, an eigenleg shadow s modulo p has an integral λ-eigenvector lift **if and only if** it has a lift modulo p². There is no separate obstruction at p³ or beyond. This does not prove that the weight-76 negative shadow lifts at all. It sharpens the unresolved image test in [the ternary discussion](https://github.com/eliottcassidy2000/math/blob/2c8824de9fafb9364f279628c029e36d3db90dd0/research/erdos-moore-weight76-integer-lift-119-152.md).

## Explicit integral completion

The constant eigenvalue is 57; 57−λ is 50 for λ=7 and 65 for λ=−8. At p=3 the constant line can always be removed from a mod-p² solution: the sum of its coordinates is zero modulo p², because 57−λ is a unit. For p=5 the corresponding claim is made **on the centered lattice**: the mod-p² lift itself must have coordinate sum zero modulo p². This centered qualification is necessary to the argument, since 57−λ is not a unit at 5.

Using that sum condition, choose a centered integer representative x of the mod-p² lift by changing one coordinate by a multiple of p². Set B=A−λI and d=(μ−λ)/p (equal to ±5 for p=3 or ±3 for p=5). On centered vectors, B²=p d B. Since Bx is divisible by p², the vector

    w = d x − Bx/p

is integral and centered. The matrix identity gives Bw=0 exactly, and modulo p we have w=d s. Multiply by any integer inverse of d modulo p to recover precisely s. The converse is immediate by reduction.

Equivalently, on the centered integer lattice, the image saturation of B is killed modulo its actual image by 15: on the rational image, B acts as multiplication by ±15. At either bad prime its Smith scales therefore have valuation at most one. The first lost precision is also the last. Compare the archive's [half-address Smith-budget distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/535467695c256eada77f3c829d6dceaf88679287/concepts/information/half-address-parity-legs-and-mixed-arity-smith-budget.md): the relevant resource is the saturation exponent, not merely the size of a visible residue bank.

## Ternary weight-76 consequence

For the signed marked vector z and signed triple vector t, set M=A+8I. Since Mz=3(3z+t), the exact remaining question for the negative leg is t∈im(M mod 3), equivalently t orthogonal to ker(M mod 3) by symmetry. A solution of that image test gives a mod-nine lift and the displayed formula then gives an actual integer eigenvector with the same 76-site shadow. The conditional lower bound of 152 shares for any such lift still applies. For the positive leg the known symmetric pairing obstruction modulo nine already excludes integral lifts, without a separate prime-power tower.
