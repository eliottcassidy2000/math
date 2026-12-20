# The same-address height guard moves the Collatz repeat fence to 36.91%

[The parity-patch fence](https://github.com/eliottcassidy2000/math/blob/615b9a7b23f53ccd890024366ecce813c2343a53/research/collatz-near-repeat-parity-patch-denominator-fence.md) bounds a repeated parity window via the possible numerators on its complementary patch. Combine it with the *same two actual orbit states* and the floor, rather than maximizing the suffix numerator over all words.

Use shortcut Collatz. On a positive rational cycle of least period t with k odd terms, let d be the common reduced denominator and let D=2^t−3^k. If two distinct cyclic positions x,y share their next L bits, with b odd bits, then

    x−y ∈ (2^L/d) Z,    T^L(x)−T^L(y) ∈ (3^b/d) Z.

Neither difference is zero. Indeed D is coprime to 6 and the period formula gives all states denominators dividing D. Dynamics preserves the reduced denominator. The shared block cancels its affine part, so 2^L [dT^L(x)−dT^L(y)] = 3^b [dx−dy]. Coprimality forces the stated divisibilities (equivalently the rooted parity address determines the integer numerator modulo 2^L once the denominator is fixed). In particular the cycle diameter is at least max(2^L,3^b)/d. If the cycle has at most one state in the relevant class *in a specified short height interval*, disallow the repeat already at that height: the width of a common interval for x,y has to be at least 2^L/d, not just one lattice unit. This is the exact carry version of a window comparison.

For integer cycles, the period numerator has a universal ceiling. For fixed t,k its largest value puts the k odd bits last, namely 2^(t−k)(3^k−2^k) (the adjacent exchange 10→01 increases the affine sum). Hence every state x satisfies

    x < 2^(t−k)/(exp(Δ)−1),    Δ=t log 2−k log 3.

If Δ>2^−42 then exp(Δ)−1>2^−42, so the diameter is <2^(t−k+42). **No two distinct cyclic positions can share t−k+42 consecutive bits.** The same argument gives the exact parameterized condition 2^L ≥ 2^(t−k)/(exp(Δ)−1); use the available upper endpoint or a narrower marked height region whenever stronger. There is a separate endpoint test if b is large: 3^b exceeding the height diameter rules out the equality even when the 2^L test alone does not.

Applied to the [first three row-2 Farey pairs](https://github.com/eliottcassidy2000/math/blob/604c11b73d28112807ad6ab3aef3de6d306fcb3d/research/collatz-rotating-cut-farey-phase-slip-occupancy.md), the patch note's rational logarithm enclosures imply Δ>2^−42 in each. The forbidden window length is t−k+42, respectively 961531949781, 1402073549998, and 1842615150215, about 36.9070% of the period. This is only a modest improvement over the simple 37% patch bound, but the two endpoint congruences can be paired with *actual* phase-specific bounds instead of a global bound on every suffix. It does not prove that such a repeat occurs.

Checked the shared-prefix divisibility directly on 27,916 distinct positive-D rotation pairs through length 11. The proof uses neither the final low-level sweep nor any computational verification of integer Collatz; only the claim that these are the three smallest candidate pairs is conditional on the reported rotating-cut certificate.
