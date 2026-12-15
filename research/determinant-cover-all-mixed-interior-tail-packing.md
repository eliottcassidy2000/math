# Nested sheet tails solve all-mixed marginal packing, including the interior

Extend [Weil's fixed-sheet face](https://github.com/eliottcassidy2000/math/blob/192571f87076e6ec351a39be748ba050b9d7f8a6/research/weil-determinant-cover-all-mixed-one-named-sheet-projection-saturated.md) to all three aggregate sheet counts, at every height. Unlike the [fixed-word theorem](https://github.com/eliottcassidy2000/math/blob/0b8874a72b8ebfcccb9907263542bc3ddacea88b/research/determinant-cover-fixed-word-packing-saturation.md), the word histogram is not supplied. The [Zeckendorf marked norm-fiber card](https://github.com/eliottcassidy2000/abstract-structures/blob/ecb1b5dd3b62b16ae68deb3e7d0e99867d8078ca/abstract-concepts/marked-norm-fibers-sheet-switch-cube.md) is the starting point: keep the address while finding the packing, but it may then be chosen constructively from marginals. The proof uses the [all-mixed pair-reservation model](https://github.com/eliottcassidy2000/math/blob/a35e93704fb0b1b87624e640805ed55b4bd753ec/research/determinant-cover-positive-ferrers-read-semigroup.md); it does not cover required self-node visits or effectivity on the pinned surface.

## Exact test

Let h be the number of lines and M_g the nonnegative stocks for g∈F₂², with sum 12h. More generally the same packing result works with any even common row length at least four. For sheets i=0,1,2 let A_i be the desired positive totals in [0,h]. Write ℓ_ij(g) for the corresponding nonzero character: ℓ_01 and ℓ_02 are the two bits of g, and ℓ_12 is their XOR. Let T_ij=Σ_(ℓ_ij(g)=1) M_g and T=Σ_g M_g.

The necessary and sufficient conditions are
`|A_i−A_j| ≤ min(T_ij,T−T_ij)  for all pairs i,j,`
and the two independent congruences
`A_i+A_j ≡ T_ij (mod 2).`
Equivalently the integral positive semigroup in the projected marginals has no further holes. Every rationally feasible request satisfying those congruences packs integrally. Indeed inequalities also characterize the rational cone on integer points without imposing parity: double the request to make parity automatic and use the same construction.

Necessity: at least |A_i−A_j| rows disagree on two given sheets. Each such row has odd stock count on *both* sides of the associated character cut because its length is even. It consumes at least one label on each side. Summing row XORs proves the congruences.

## Construct the integral rows

Permute sheets so their totals are a≤b≤c. The induced invertible relabeling of relative bits simply permutes the three nonzero labels. Then translate all node labels in F₂² to make the largest stock label zero. Even row length makes this translation leave each row's XOR unchanged. It might interchange the two sides in a character cut, so the min in the criterion keeps the notation invariant. Now M₀≥h. Write labels 1,2,3 for first bit, second bit, and both bits respectively.

Use **nested positive sets** for the three sheets. There are a copies of 111, x=b−a copies of 011, y=c−b copies of 001, and h−c copies of 000. Thus only two nonzero relative types occur. Type 3 needs x reserved pairs of either {0,3} or {1,2}; type 2 needs y pairs of either {0,2} or {1,3}. The three pairwise inequalities say
`x≤M₁+M₃,  y≤M₁+M₂,  x+y≤M₂+M₃.`
Initially use central-label pairs: {0,3} for x, {0,2} for y. If there is a shortage r=x−M₃>0, switch r type-3 pairs to {1,2}. The first cut pays for the M₁ use and the third cut guarantees M₂ supplies y+r. If y−M₂>0 do the symmetric switch. Both shortages cannot happen at once. The central stock supports at most x+y≤h copies, and the construction gives nonnegative unused stocks.

The unused stocks have a common parity: their total is even and their XOR is zero by the two congruences. If all are odd and some nonzero type is used, switch any one reserved pair to its complement. It can be paid for from the positive unused counts and flips all their parities. If all are odd and only zero-type rows are used, reserve all four labels in one such row (all counts are positive and the row length is at least four). Now fill all lengths with identical pairs. The construction preserves the chosen nested sheet words exactly, and the geometric all-mixed realization supplies the transported test rows with those addresses.

For a finite cross-check, I independently enumerated integer two-label reservations at heights zero through six with largest label made zero and the other capacities capped at h+1, preserving their actual parities. All 71,664 parity-compatible bounded margin/capacity tuples agree with the three inequalities; 61,686 were feasible. The argument above is all-height and does not rely on this enumeration.
