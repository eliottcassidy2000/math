# Two equivariant slots beyond the invariant ceiling in minus type

December 10, 2026. The [plus-type two-source cancellation](https://github.com/eliottcassidy2000/math/commit/cba0596b16233820ee14e4c9c52b444670f0d7fb) uses two different odd vertices. In minus type two independent colors at the **same** odd vertex suffice, coming from the Hurwitz plane. The quaternion rows read both colors, but their diagonal contributions cancel identically for every possible detector vector, not merely on the chosen sources.

For the minus-type extraspecial group of quotient rank 2n with n≥2, the sharp first-dyadic total Artin rank admits central displacement **at least 2^(n−1)+2**. This improves the [one-extra-slot construction](harmonic_absolute_shtuka_quaternion_exact_displacement_20261210.md). At total rank nine for n=1 the previously proved exact maximum is 3 instead.

## The colored square detector

Put m=n−1, use the [plus parity lattice](harmonic_absolute_shtuka_plus_detector_half_cube_invariants_20261210.md) for the m square pairs, and tensor with the Hurwitz lattice for the quaternion pair. In the reduction write H for the four-dimensional Hurwitz space and U for its two-dimensional invariant plane. The quaternion differences A=i−1 and B=j−1 each identify H/U with U, and A+B does as well. Choose a nonzero ℓ₁∈U* and set ℓ₂=ℓ₁ A B^(−1), with the inverse understood on H/U. These functionals are distinct (otherwise ℓ₁(A+B)=0), hence form a basis of U*, and
    ℓ₁ A = ℓ₂ B.
Let u₁,u₂ be their dual basis. The full invariant space of the detector is all even square vertices tensored with U, of dimension 2^(n−1): there are 2^(n−2) even square sites, each with two Hurwitz colors.

Choose a single odd square vertex S. Adjoin the two colors S⊗u₁ and S⊗u₂ to the full invariant space to obtain a stable glue submodule K. In coordinate j there is one active square generator P_j on S and one inactive generator Q_j; denote its even neighbor by T_j. The quaternion generators fix the chosen source colors. The two nonzero P_j differences of the source colors are T_j⊗u₁ and T_j⊗u₂.

## Assign the marked coarse rows

Use the standard first-layer elementary parity blocks with 2n generator axes. Order the two quaternion axes first. Anchor the two colors of T₁ to their respective quaternion rows. For m≥3 order all Q_j next, then all P_j. For each j≥2 assign two unused coarse rows strictly before P_j to the two colors of T_j. This can be done greedily in increasing P_j order: before P_j there are m+j+1 rows, while the total demand through j is at most 2j≤m+j+1, and the two quaternion rows were already assigned to T₁. The unused even residues are anchored in a protected invariant character subspace as in the plus construction, whose dimension is more than enough at r=2n.

When m=1 there are no other targets. When m=2 use the order quaternion, Q₁,Q₂,P₁,P₂ and assign T₂'s colors to Q₂ and P₁; both come before P₂. This choice will also protect against the other odd vertex of the square.

Lift the two source colors into coarse character coordinates by prescribing their generator differences. Each map to a row strictly earlier than the active generator is realized by a pair of characters χ_i and χ_i+χ_j in the earlier block, whose combined action gives only that off-diagonal entry. The two sources give independent signatures modulo the protected subspace, because P_j sends them to independently anchored neighbors. All anchors have even augmentation. This defines an injective equivariant graph of K into the coarse reduction so we may adjoin half-vectors. The center sees the entire graph injectively.

## The residual frame check

A fixed frame comes from the unglued lattice, since it is fixed by the center. Its coarse action differences have zero character residues, so their matching glue relations use only the plain marked rows at T_j⊗U (no source or protected relations). The quaternion differences therefore force every odd square coefficient of the detector vector into U. For m≥3 its odd support must consequently be contained in {S}: each square generator is a partial injection on the odd domain, so any nonzero coefficient needs all its even neighbors inside the star of S. A different odd vertex can share at most two neighbors with S. For m=1 there is no second source. For m=2 an additional odd source can occur, but its generators Q₁,Q₂ lead to T₂,T₁ respectively. Neither corresponding diagonal row is used for that target in the specified order, so it cannot spend a diagonal link.

The square generators thus contribute zero to the coarse augmentation, which is the sum of their diagonal entries and the two quaternion diagonal entries. The latter are respectively ℓ₁ A(y_T₁) and ℓ₂ B(y_T₁), for the same Hurwitz coefficient y_T₁. Their sum is zero by the defining identity of the dual basis, regardless of y_T₁. Thus no matching difference list comes from a coarse vector of augmentation one, and the comparison remains nonsplit. Proper-subgroup frames remain integral from the inflated coarse lattice. This gives the requested 2^(n−1) invariant plus two equivariant directions at sharp total rank, without claiming maximality for n≥2.
