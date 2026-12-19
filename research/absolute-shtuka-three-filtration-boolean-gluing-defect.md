# What the triple filtration table misses: one distributivity quotient

This follows the [strict Gram counterexample](https://github.com/eliottcassidy2000/math/blob/523c57f14417fda08ae6ac49a78ab895ea01404c/research/absolute-shtuka-three-filtration-joint-law-gram-passes.md). Three binary filtrations are subspaces A,B,C of V. Use the ranks of **all** intersections, including A∩B∩C. The corresponding numerical law can exist without a simultaneous split basis. The missing datum has an exact dimension:

    Δ = dim[(C∩(A+B))/((A∩C)+(B∩C))]
      = r_A+r_B+r_C−r_AB−r_AC−r_BC+r_ABC−dim(A+B+C).

The formula follows by taking the dimension of C∩(A+B) and subtracting that of the denominator. It also proves that the dimension is independent of which filtration is singled out. The spaces under the quotient are intrinsic and stable under any common linear or semilinear transport.

## Exact numerical and geometric tests

All seven nonempty Möbius atoms of the full rank table are automatically nonnegative. Triple membership has rank r_ABC, exact pair membership is dim[(A∩B)/(A∩B∩C)] in the AB case, and exact single membership for A is dim[A/((A∩B)+(A∩C))]. The empty atom is

    codim(A+B+C) − Δ.

Thus the numerical law exists iff the spare all-low codimension covers Δ. Adding t free all-low directions gives a numerical law exactly when t≥max(0,Δ−codim(A+B+C)). The transportable quotient itself is unchanged by such padding.

The three original filtrations admit a common adapted basis iff Δ=0. Necessity is immediate for coordinate subspaces. For sufficiency first choose the triple block, then choose independently three complements to it in AB, AC, BC. Their sum with the triple block is direct: any relation places the AB component inside C, hence inside the triple block, and likewise the other components. Choose one further complement in each of A,B,C to the pair pieces that lie in it. If Δ=0, these new complements and all pair/triple pieces span A+B+C in exactly its dimension, by the displayed formula, so their sum is direct. Extend to V. No scalar Gram condition replaces Δ.

## Same complete numerical law, different intrinsic gluing

In three-space take A=⟨e₁⟩, B=⟨e₂⟩, C=⟨e₁+e₂⟩; or take A=⟨e₁⟩, B=⟨e₂⟩, C=⟨e₃⟩. Both rank tables (all intersections, not just pair marginals) are identical and have a unique law with one unit in each singleton and zero elsewhere. In the first arrangement Δ=1 and the third ambient line is spare; in the second Δ=0 and no ambient line is spare. This remains a distinction with identity transport. Indeed the third edge of a dependent triangle is precisely what the ambient rank slack can conceal.

These statements are for ordinary vector-space realizations. For lattice and Frobenius gluing, preserving Δ is only the first requirement: when Δ vanishes, a compatible retraction can still face the [ordered Witt return obstruction](../05-knowledge/results/shannon-witt-matrix-monodromy-smith-20261219.md). This does not assert a failure of the special Gaussian path family in the formal source.
