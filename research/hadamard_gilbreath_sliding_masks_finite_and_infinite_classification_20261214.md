# Consecutive-window agreement by itself is maximally ambiguous

Use the [one-spare all-subset obstruction](https://github.com/eliottcassidy2000/math/commit/ef000c0ca33ed60c30a75b580b6409d0310ca519) and [Cauchy's adaptive three-subset test](https://github.com/eliottcassidy2000/math/blob/d1c327d718a24b64a79285d2486c034f374dbcf1/research/gilbreath_one_spare_sharp_all_subset_winner_masks_20261214.md). This isolates how much is actually lost if we drop the inward-deletion test and compare only consecutive windows.

For any m>=3 and any finite number of consecutive m-windows, **exactly 2^(m-1)-1 comparison masks can be shared** (with at least two windows and arbitrary strictly increasing integer input). They are precisely all constant-by-row patterns of left/right up to the first tie row, with ties in every remaining row. Comparing neighboring windows forces constant rows by shared source intervals; once a whole row ties the next difference row is zero. These are the only constraints.

To construct any such finite mask, let s_r=+1 for right and -1 for left for its k strict comparison rows. Set epsilon_0=1 and epsilon_r=product_{i<=r}s_i. Choose top gaps in the Newton basis
```
  g_j = sum_{r=0}^k epsilon_r Q^(k-r) binom(j,r),
```
with a large positive integer Q. For each r<=k the ordinary difference Delta^r g_j has leading term epsilon_r Q^(k-r); all other terms have smaller Q degree, so on the given finite range it has sign epsilon_r. For r=0 this also makes the gaps positive. The actual height in layer r on the strict rows is epsilon_r Delta^r g_j, giving comparison sign s_r. Higher differences vanish. Count by the number of strict rows, sum_{k=0}^{m-2}2^k.

**The infinite comparison.** For a positive real gap sequence, assume every comparison layer is spatially constant in its winner mark along the entire infinite tape. Its possible profiles are R forever, R^k then only ties, or R^k then L forever. If a layer first wins left, its positive inputs are strictly decreasing; its output is positive summable by telescoping. A positive summable sequence can neither rise strictly forever nor be a nonzero constant, so its next constant mark is left. The argument iterates. Every listed profile is possible: use increasing exponential gaps, a degree-k polynomial with positive Newton coefficients, or such a polynomial plus a suitably small (-1)^k lambda^j term for 0<lambda<1. In the last case Delta^k is a constant plus a decreasing positive exponential; its output begins the left tail. For positive integral gaps even the first left layer is impossible, since its input would be an infinite strictly decreasing positive integer sequence. Thus every finite strict pattern can persist for arbitrarily long integral tapes, but an infinite integral tape with constant-row marks cannot sustain any left mark.

This is a finite-versus-infinite distinction for synthetic ordered pools, not a theorem prescribing prime-gap masks.
