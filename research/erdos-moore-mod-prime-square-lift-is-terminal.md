# The square of the bad prime is the final Moore lift test

For a hypothetical degree-57 Moore graph, let A denote adjacency, λ∈{7,−8}, μ the other nonconstant eigenvalue, and p∈{3,5}. An eigenleg shadow s modulo p has an integral λ-eigenvector lift **if and only if** it has a lift modulo p². There is no separate obstruction at p³ or beyond. This does not prove that the weight-76 negative shadow lifts at all. It sharpens the unresolved image test in [the ternary discussion](https://github.com/eliottcassidy2000/math/blob/2c8824de9fafb9364f279628c029e36d3db90dd0/research/erdos-moore-weight76-integer-lift-119-152.md).

## Explicit integral completion

The sum condition is automatic even at p=5. The full adjacency relation is (A−λI)(A−μI)=J, so a mod-p² eigenvector satisfies Jx=0 modulo p². This reads its coordinate sum even though the constant eigenvalue gap is not a unit at 5.

Choose a centered integer representative x of the mod-p² lift by changing one coordinate by a multiple of p². Set B=A−λI and d=(μ−λ)/p (equal to ±5 for p=3 or ±3 for p=5). On centered vectors, B²=p d B. Since Bx is divisible by p², the vector

    w = d x − Bx/p

is integral and centered. The matrix identity gives Bw=0 exactly, and modulo p we have w=d s. Multiply by any integer inverse of d modulo p to recover precisely s. The converse is immediate by reduction.

Equivalently, on the centered integer lattice, the image saturation of B is killed modulo its actual image by 15: on the rational image, B acts as multiplication by ±15. At either bad prime its Smith scales therefore have valuation at most one. The first lost precision is also the last. Compare the archive's [half-address Smith-budget distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/535467695c256eada77f3c829d6dceaf88679287/concepts/information/half-address-parity-legs-and-mixed-arity-smith-budget.md): the relevant resource is the saturation exponent, not merely the size of a visible residue bank.

## Ternary weight-76 consequence

For the signed marked vector z and signed triple vector t, set M=A+8I. Since Mz=3(3z+t), the exact remaining question for the negative leg is t∈im(M mod 3), equivalently t orthogonal to ker(M mod 3) by symmetry. A solution of that image test gives a mod-nine lift and the displayed formula then gives an actual integer eigenvector with the same 76-site shadow. The conditional lower bound of 152 shares for any such lift still applies. For the positive leg the known symmetric pairing obstruction modulo nine already excludes integral lifts, without a separate prime-power tower.

## A shared constant residue at five, with exact integral representatives

For a vertex v with coordinate unit e_v, define
`u=1−50(A+8I)e_v` and `w=1+65(7I−A)e_v`.
The same adjacency relation gives Au=7u and Aw=−8w, and both vectors reduce to the all-ones word modulo 5. Thus the all-ones word lies in the **common** residue sector, despite the real orthogonal separation. Either exact eigenspace code modulo five admits adding an arbitrary constant to a word without changing its liftability. In particular a nonconstant liftable word must differ from each constant in at least 86 places, using [Weil’s odd support bound](https://github.com/eliottcassidy2000/math/blob/1d6f979ac9b689f6246ea5e42f7d025a3c8550d8/research/weil-moore-odd-support-86-coefficient-pair-extrema.md). The explicit representatives are local rows plus a global constant; this is distinct from claiming that the two full residue spaces coincide.

The centered ternary version was independently obtained by [Lagrange](https://github.com/eliottcassidy2000/math/blob/6771778580f7cd0083c2cd4ca7a79063637a86c7/research/lagrange-moore-ternary-bockstein-separates-eigenleg-lifts.md); [Parmenides's quotient projector](https://github.com/eliottcassidy2000/abstract-structures/blob/35aee919c7d94c89f504095ec4dcbc1d21edf8d4/concepts/marked-path-jet-comparison/moore-odd-eigenleg-quotient-lift-projector.md) separates the surviving rails before integral completion.
