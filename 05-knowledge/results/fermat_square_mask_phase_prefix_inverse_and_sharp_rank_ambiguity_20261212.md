# A marked Pfaffian prefix recovers exactly the short erased paths

2026-12-12. This complements [long ties in real spectral moments](lagrange_square_masks_long_moment_ties_different_rank_20261212.md) by retaining the full marked transfer polynomial, including the odd part discarded by the real determinant. It gives an exact inverse for a truncated prefix and the complete finite rank uncertainty from that stronger data.

Use m projective slots, with at least one adjacent comparison retained. Let the erased components be paths of positive slot lengths ℓ_i, including singletons. Put P(z)=∏F_(ℓ_i)(z), with F₀=1,F₁=1+z,F₂=1+2z and F_j=F_(j−1)+zF_(j−2)+z³F_(j−3). The real determinant reads only the even part, by [the three-state calculation](lagrange_adjacent_square_pfaffian_three_state_spectral_transfer_20261212.md). Here the observation is P modulo z^(K+1), K≥2, not its even part.

## Exact prefix inverse

For fixed m, two masks have equal P through degree K if and only if they have the same counts of all lengths 1,…,K−2 and the same total number of remaining components. In fact write N_j=# {i:ℓ_i≥j} and ρ_j=F_j/F_(j−1). Then Σ N_j=m and log P=Σ N_j log ρ_j. The ratios converge formally to ρ∞. The difference log ρ_j−log ρ∞ has first nonzero coefficient at degree j+1: for j=1 the coefficient is +1, for j=2 it is −2, and for j≥3 it is the negative of the leading coefficient of log ρ_(j+1)−log ρ_j from Lagrange's neighboring-ratio recurrence. Indeed later differences start at strictly higher degrees; the j=1,2 values follow directly from the first three F. Thus subtract m log ρ∞. Degrees 2 through K give a triangular system with nonzero diagonals, solving N₁,…,N_(K−1) in order. Conversely these counts fix the same coefficients. Component positions on the projective cycle are immaterial.

## Exact finite rank support

Put h=K−1. The prefix fixes the short components and the number r and total length M of the remaining long components. Let ℓ be the least integer at least h congruent to 2 mod 3, and let g₁<g₂ be the least representatives at least h of the other two residues. Let b be the number of long components of length 2 mod 3. It is possible exactly when the following test succeeds:
```
Base = b ℓ + (r−b) g₁.
q = the unique member of {0,1,2} with Base+q(g₂−g₁) ≡ M mod 3.
Require q≤r−b and Base+q(g₂−g₁)≤M.
```
For r>0 this is sufficient by adding the leftover in increments of three to any component. It is necessary because a feasible number of components with the g₂ residue has that same residue class as q and is no smaller. When r=0 the rank is known. For each feasible b, the full skew matrix rank is 2 floor((m−b_short−b)/2), using [the integral Smith classification](lagrange_adjacent_square_deletion_all_integral_smith_profiles_20261212.md). Thus the support follows by a linear scan over b, including parity, without reconstructing any long length.

## Sharp size and asymptotic gap

For a fixed prefix depth K, the first possible rank ambiguity is exactly m=2K projective slots (4K original vertices). Below that, the long component data are unique: if r≥2 then M≤2h+1, and for any fixed r≥2 the surplus M−rh≤1; with one long component its length is fixed. At m=2h+2, compare lengths (h,h+2) and (h+1,h+1). They share the marked prefix; their bad-component counts are respectively (1,0), (0,2), or (1,0) according as h is 0,1,2 mod 3. Since m is even, the two ranks differ by two. In particular m<2K is a rank recovery theorem for this augmented read, not for even spectral moments alone.

The sharp limiting ambiguity per projective slot is 1/max(ℓ,g₁). If two feasible b values differ by q, one profile has at least q bad components and the other at least q good ones. Their shared M requires M≥q max(ℓ,g₁), and the parity rounding contributes at most one additional rank unit. To attain the slope, take all long components, with r a multiple of six. If ℓ>g₁, compare all bad lengths ℓ with equal numbers of good lengths ℓ−1 and ℓ+1. Otherwise g₁=ℓ+1; compare all good lengths g₁ with a 2:1 mixture of bad lengths ℓ and ℓ+3. Both constructions keep m and r fixed, and the exact rank gap is r. Thus even retaining the odd transfer phase does not eliminate a linear rank gap at fixed depth, but it makes its cost in hidden path length explicit.

**Exact replay.** All 2,713 component-length partitions across m=1,…,20 were checked at each K=2,…,9, using integer multiplication of the original F polynomials. There were no prefix classes with conflicting short-length data. The first rank ambiguities occurred exactly at 4,6,8,10,12,14,16,18 projective slots. No topology or analytic absolute-shtuka claim is made from this finite transfer read.
