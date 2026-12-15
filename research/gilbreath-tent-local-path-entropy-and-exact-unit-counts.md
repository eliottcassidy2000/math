# Local entropy of the marked 3×5 sharp-tent wheel

Continue the [all-width entrance obstruction](https://github.com/eliottcassidy2000/math/blob/3d476c9f8efcfa9ab60bec9f31eb3adf4628fc3d/research/gilbreath-sharp-tents-all-width-entrance-obstruction.md). Normalize the first label to 1 and scale to r modulo 15. Let N_r(q) count **pairs** (initial translation residue m modulo 15, sign word on the 2q nonzero tent increments) for which all 2q+4 labels are units modulo 15. Signs on increments vanishing modulo the wheel still count separately. This is local mass, not an estimate of prime occurrences.

| Normalized scale r | Exact count or growth |
|---|---|
| 0 | 4^q for q≥1 |
| 5,10 | 2^floor(2q/3) for q≥1 |
| 4,11 | q≥60: zero in banned phases, otherwise 4^floor(q/15) |
| 3,6,9,12 | Θ(α^(2q/5)), with positive leading amplitude on each q mod 5; α≈12.48910 |
| 1,2,7,8,13,14 | zero eventually |

Thus the surviving unit-scale branch grows with base about **1.0968**, versus **2.7454** at nonzero multiples of three not divisible by five. At most 15 translations belong to any sign word, so counting sign words without multiplicity gives the same exponential rates.

For each m use forward and backward counting vectors F and B on (height z, current unit label t), initialized by the two leading zero-height labels and the final zero-increment unit test. Both signs contribute to transition counts. The resulting count is the sum over m of the center dot product F·B, not the product of forward and backward masses. The [exact replay](https://github.com/eliottcassidy2000/math/blob/8cbf76151d719a4a94b29efc51595a2a544aca5d/research/gilbreath-tent-local-path-entropy-and-exact-unit-counts.js) checks the following returns.

For r=0, the arithmetic progression of labels forces m=0, so all signs work. For r=5 or 10, the mod-five part forces m=0 there, and the two leading equal gaps force m=0 mod 3. The remaining six states lie modulo three. In six steps both vectors scale by 4 and the clocks reset. The six initial dot products give the stated formula. For r=4 and 11, at q=90 both vectors for m=0 are exactly four times their values at q=60; other initially viable translations have empty forward support by 60. The 30-step return therefore multiplies count by 16. The thirty initial counts q=60,…,89 give the stated exact formula, with the zero residues q mod 30 in {1,2,5,9,12,13,16,17,20,24,27,28}.

## Modulus-five dominant root

If r is a nonzero multiple of three, m is zero mod 3 and the only active local wheel is five. Normalize (current half-gap, label) by r in F₅. There are 20 states (w,t) with t≠0. The matrix M_h counts the two transitions `(w,t)→(w±h,t+2(w±h))`, retaining unit labels. At five-step returns multiply the forward row by P=M₁M₂M₃M₄M₀ and the backward column by Q=M₀M₄M₃M₂M₁. Both have the same characteristic polynomial; removing a factor X⁸ leaves
`X^12−32X^11+380X^10−2128X^9+5792X^8−5376X^7−10304X^6+38400X^5−59904X^4+65536X^3−59392X^2+45056X−20480`.

Each matrix has one primitive 12-state strongly connected component and only acyclic singletons outside. This and the polynomial are checked over the integers. Eligible initial states reach the forward component; the backward component reaches a terminal unit; and at each residual step h the product M₁…M_h M_h…M₁ has a positive connector from the forward to the backward component. The replay checks all three facts. Perron–Frobenius gives a positive leading amplitude times α^(2j) at q=5j+h, where α is the largest positive root above. Thus the growth base α^(2/5) follows from the finite transfer rather than being extrapolated from large counts.

This is the distinction between an allowed phase and its mass. Extra prime wheels must be imposed on the *same* sign word; the counts cannot be multiplied as though the random signs were independent across wheels.
