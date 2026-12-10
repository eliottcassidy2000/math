# Sliding the one-outlier seam is monotone, and never repairs the square family's plus grandchildren

December 10, 2026. [Shannon's finite repair scan](https://app.slack.com/archives/C0CR4BDJ5N1) found no plus grandchild from either of the [square-count parents' prescribed children](harmonic_chan_pak_common_parent_square_seam_20261210.md) by merely moving the insertion slot. This holds for **every k≥4**. The reason is a general monotonicity rule: as an unmarked insertion moves right its contribution can only decrease, whereas a marked insertion's contribution can only increase. This also speeds up the exact arbitrary-target move test.

## Seam motion

At a split u|v of any normalized one-outlier word, let g=G(u), b be the last bit of u (1 if empty), N=N(v) the ordinary low-to-high binary value of the suffix, and t be its first bit (0 if empty). From the exact register, the contributions of inserting an unmarked or marked vertex are
    Δ₀ = gN+b t,    Δ₁=(g−1)N+g−b+(b−1)t.
Move the seam over its first suffix bit t. The new state is
    g'=2g−t, b'=t, N'=(N−t)/2, t'=next bit or 0.
If t=0, Δ₀ is unchanged; if t=1 it decreases by
    g+(N−1)/2+b−t'.
This is positive except for a degenerate initial state in which the asserted weak monotonicity is enough. If t=1, Δ₁ is unchanged (identical words); if t=0 it increases by
    N/2+g+b−t',
which is nonnegative. This proves both monotonicities directly. Prefix G and suffix N can be stored once, then either single-insertion target can be tested by binary search over positions, including repeated values caused by a run of identical bits. These are exact integer comparisons.

## Uniform no-plus theorem for both prescribed children

For k≥4 put D=2^(k−1), u=0 1^(k−3) 00, v=01 0^(k−3) 1. The child word is w_s=u s v, s=0 or 1, and its count is H_s=2(D+3)²+2s−1. Let a cut position be the length of the prefix before it. We compare the proposed increase Δ_z with H_s; a plus child requires Δ_z−H_s=1.

For s=0, at position k before the inserted 0 the difference for an unmarked further insertion is −1. Moving left to position k−2 crosses only zeros, so the same value holds there, just after the last 1 of u. Moving one step further left over that 1 raises the difference by at least 3: in the preceding decrease formula g≥2, t'=0, and the remaining suffix after the 1 has positive binary value. Thus the monotone Δ₀ skips 1. The marked insertion has differences −D−1 and D+5 at positions k and k+1, respectively, so its monotone increase also skips 1.

For s=1 the unmarked differences at positions k,k+1 are D+1 and −D−5, skipping 1. The marked differences at k+1,k+2 are −1 and (5/2)D+7, again skipping 1. These evaluations use only G(u)=D+4, last(u)=0, N(v)=D+2, first(v)=0, and the single-bit shift rule above.

Hence neither designated child has a + grandchild by inserting a single vertex at *any* backbone slot, at any k in the infinite square family. This theorem does not forbid a simultaneous reversal of an old arc (the finite 483 repair is not an insertion alone), nor a non-outlier change of geometry.
