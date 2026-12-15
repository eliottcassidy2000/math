# Two row-weighted angular marks: the exact carry is their common prefix

The [row-weighted singleton theorem](https://github.com/eliottcassidy2000/math/blob/67e92275c205f4e2f8245e0d4df9d5b39c4d2cd5/research/scalar-angular-single-mark-exact-threshold-all-depths.md) and [whole-layer supported seam](https://github.com/eliottcassidy2000/math/blob/96dd069c7255a7fbdaf57c19fc238cd3c8d89687/research/scalar-angular-exact-support-all-quotient-depths.md) leave a marked question: how early can two specified marks jointly hide a change? The answer is their shared projective prefix, not the unmarked Smith profile.

Take the **row-weighted** angular image of (Z/p^b)^2, p odd, weight ω^j with 1≤j≤p−2, and the compatible normalized projective generators. The isolated output step at depth d is s_d=p^(b+d−1). Divide each output coordinate by its own s_d. For a change supported on two specified marks C,D, write the normalized amplitudes w_C,w_D in Q_p.

* At different depths, the exact two-mark lattice is Z_p × Z_p: neither coordinate can move earlier than its singleton threshold.
* At equal depth d, let ℓ be the number of levels of common projective prefix (zero if the two points already differ mod p). The exact lattice is
```
w_C,w_D ∈ p^(−ℓ) Z_p,     w_C+w_D ∈ Z_p.
```
Equivalently, the extra generator is the difference of the two coordinate vectors, divided by p^ℓ relative to their singleton step. For non-normalized generators the sum is twisted by the corresponding Teichmüller units. For example, at b=3 two top marks that first separate at level 3 admit a joint change of size p³, not p⁵; top marks separating at level 2 admit one of size p⁴.

## Inverse calculation

Use the [reciprocal inverse identity](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md) with inverse character η=ω^(p−1−j). A reciprocal row of depth r reads an input of depth d at level t=r+d−b: zero for t≤0; otherwise the read on the normalized amplitude is p^(t−1) times the projective angular kernel F_t. This follows by multiplying the reciprocal row factor p^(r−1) by s_d and dividing by p^(2b−1). Integrality of those reads is necessary and sufficient.

At unequal depths, choose the first visible row depth for the deeper mark (t=1 there); the shallower mark gives zero. A unit evaluation forces the deeper amplitude integral. Subtract it and apply the same argument to the shallower mark.

Suppose now both depths are d. If they share the level-one mark, the level-one read imposes exactly integrality of their sum; at every level up to ℓ their columns coincide. If ℓ=0 the level-one columns have a unit 2×2 minor: a test direction on each column's zero line is nonzero on the other. At the first separation t=ℓ+1≥2, the columns are two children of the same projective parent. Test at each of their two child labels: the diagonal reads zero and the off-diagonal reads a unit. This forces p^ℓ times both amplitudes to be integral. Every later read already has at least p^ℓ in its scale and poses no additional condition. These tests also prove sufficiency when ℓ=0.

## Consequence for the first relaxed digit

More generally at the relative one-digit relaxation (w_C=u_C/p at every mark), the only nontrivial equations are the elementary angular kernel on the sums of u within each depth and each level-one fiber. Different depths decouple since only t=1 contributes modulo p. At depth one the associated code has distance p+1−j by projective interpolation; at every depth d≥2 a sibling difference has support 2. This contrasts with the [transpose](https://github.com/eliottcassidy2000/math/blob/967c6df2f6a3c882d4978c7ed8b08df74a0cce87/research/ramanujan_angular_balanced_first_relaxed_erasure_distance.md), whose first relaxed distance is p+1−j at every depth, even for mixed-depth erasures. The [integral wave seam](https://github.com/eliottcassidy2000/math/blob/00a842cf15bf3cc6422f083d13c7be85331974b5/research/heraclitus_angular_smith_integral_wave_lattice_and_cyclotomic_seam_20261215.md) identifies a related sum-versus-oscillation distinction; here it is resolved for an individual pair at all admissible digits. No Lean projective transfer is asserted.
