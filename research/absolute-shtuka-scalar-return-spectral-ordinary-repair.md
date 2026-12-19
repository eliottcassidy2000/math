# Spectral reduction of Frobenius-stable line repairs

Let O=W(F_(p^e)), K its fraction field, σ coefficient Frobenius, and Φ an invertible σ-semilinear map preserving a full lattice L and its named rational flags. Suppose the linear full return T=Φ^e is semisimple, with all eigenvalues in Z_p^×. Write E_λ=ker(T−λ) and L_λ=L∩E_λ. Ask for a finite-index sublattice of L admitting a common adapted basis of **Φ-stable lines**. This includes, but is not equivalent to, asking merely for a Φ-invariant lattice.

There is an exact reduction to ordinary flag repair over Z_p, with a single spectral index in front. Set S=direct sum L_λ. Choose a scalar u_λ∈O^× of norm λ. On E_λ normalize by Ψ_λ=u_λ^(−1)Φ, and let P_λ=L_λ^(Ψ_λ). Intersect the named flags with E_λ and descend them to the fixed rational space. If their descended rational flags split, let d_λ be the minimum Z_p-length of an ordinary adapted sublattice of P_λ. Then the minimum O-length is
```
length_O(L/S) + Σ_λ d_λ.
```
If one of the rational descended families cannot split, no line repair exists. All optimum sublattices correspond bijectively to tuples of ordinary optima over Z_p, so the ordinary [counting law](./cauchy-absolute-shtuka-count-optimal-adapted-sublattices.md) uses the base residue cardinal p for those factors, not p^e. A zero spectral defect is not presumed.

## Proof and consequences

The norm on units of an unramified extension is onto. It is onto on the finite residue fields and, on each successive principal-unit quotient, it induces the surjective residue trace. Lifting successively and taking the p-adic limit produces u_λ. Then Ψ_λ^e=1 and Ψ_λ acts as σ on coefficients. Finite unramified Galois descent identifies L_λ with O⊗_(Z_p) P_λ; this is ordinary finite étale module descent and applies without a tameness assumption. The same descent holds for each invariant flag step and each invariant sublattice. A fixed basis downstairs base-changes to lines on which Φ is u_λ times coefficient Frobenius.

For the converse, any Φ-stable line lies in a single E_λ since T is linear and acts as a scalar on the line. Thus a repair decomposes as a direct sum of its intersections with the E_λ, in particular lies in S. Each piece is preserved by Ψ_λ and descends to a sublattice of P_λ. If the original lines were adapted to the named steps, their descended rank-one submodules are a basis adapted to the descended steps, because invariant line submodules and the direct-sum decomposition descend separately. Therefore minimizing each ordinary O-length amounts to minimizing a Z_p-length, since unramified base change preserves the length number. The spectral index then adds by the nesting M⊆S⊆L. Conversely every tuple of ordinary optima descends back to a Φ-stable line basis and attains that value.

If all return eigenvalues are distinct, each P_λ has rank one and the ordinary repairs cost zero. S is then the unique optimum, recovering the [bidiagonal separated-eigenvalue result](./hardy-absolute-shtuka-bidiagonal-frobenius-repair.md) without requiring fixed matrix coefficients or bidiagonality. For a repeated return eigenvalue, the ordinary repair inside its descended space can be nonzero: take Φ=σ on O² and mark the two lines through e₁ and e₁+p^t e₂. The spectral cost is zero, the ordinary cost is t, and enlarging the unramified residue field does not reduce it.

This is a one-prime statement for split semisimple full return with fixed-field eigenvalues. It neither asserts semisimplicity for the source nor handles Φ permuting non-fixed return eigenvalues. It does not give global arithmetic gluing.
