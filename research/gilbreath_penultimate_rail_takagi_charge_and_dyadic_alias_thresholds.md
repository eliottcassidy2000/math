# The penultimate rail has an exact dyadic charge, and sharp alias thresholds at every precision

**PROVED in the pinned three-rail model.** The [reverse decoder](https://github.com/eliottcassidy2000/math/blob/1292521d11fd9f4a758dd50114d8f95529aae92f/research/ramanujan_gilbreath_three_rail_reverse_decoder_20261215.md) inverts a specified pair of final right-rail defects. The [three-read inverse](https://github.com/eliottcassidy2000/math/blob/8e96855669d42ba682e03c0b2d6a17c81a572694/research/gilbreath_three_half_gap_rail_inverse_20261215.md) gets the first extra-bit alias at excess 4k−10. Here one scalar formula both sharpens the inverse's budget and gives every higher-bit threshold.

Use the [three-rail classifier](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md) with odd k>=11, K=k+1, even excess E, r=k+E<binom(k,2), last rail column J, and c=1, where b=d. Write V for the final defect on the penultimate rail (at column J); 1<=V<=2^(J−1) and V is odd. Define
```
phi_j(V) = dist(V, 2^j Z).
```

## A scalar charge and its monotonic interval

The exact earlier penultimate defects are v_j=phi_j(V) for 1<=j<=J. This follows from reversing v→v or 2^(j−1)−v: folding the distance to one dyadic grid into the next finer grid gives exactly the finer distance, and phi_J(V)=V. Conversely every odd V in this range folds back to v_1=1 and gives a legal penultimate history when the left parent is maximal. The positive move at j>=3 occurs iff the bits of V in positions j−1 and j−2 differ: equivalently V mod 2^j lies strictly between 2^(j−2) and 3·2^(j−2). Neither endpoint can occur for odd V. Thus the history is determined directly from adjacent bits, without a joint-state search.

In B the move at column j costs (K−j)(v_j−v_(j−1)), whereas its charge in A is just v_j−v_(j−1). Summation by parts gives the exact contribution of the penultimate rail, excluding leaf, left and last-rail costs:
```
Bcharge(V) = (K−J)(V−1) + Σ_(j=1..J−1) (phi_j(V)−1).
```
It is a finite sum of dyadic triangle waves. It need not be monotone on the whole reflection range: for K=12,J=8 the values at 125 and 127 are 506 and 504. But it is **strictly increasing throughout the relevant prequadratic candidate interval**. Indeed any candidate satisfies the coarse bound V<=1+E/(K−J). The classifier gives K−J>=4, so that bound is less than 1+k(k−3)/8<=2^(K/2). The final inequality holds at k=11 and survives increments of two since the polynomial side grows by less than a factor of two. Put m=min(J,K/2). For every candidate, the terms with j>=m+1 are linear in V. Their contribution added to the first linear term gives coefficient K−m. The terms j=1,2 are constant on odd V; the m−3 remaining terms (if any) can each fall by at most the increase in V. Therefore the net slope between odd candidates is at least K−2m+3>=3 (for m<3 the claim only improves or the interval has no pair). This proves strict monotonicity where it is used.

For each candidate left charge, subtract that charge and the leaf costs from the measured budgets. The A condition V−1 and the stronger B condition Bcharge(V) then give an exact **necessary** upper cap on V from these two contributions alone. Find it by binary search on odd V with O(J) arithmetic per test. The right rail can still prevent equality or realizability, so this prunes the [reverse decoder](https://github.com/eliottcassidy2000/math/blob/1292521d11fd9f4a758dd50114d8f95529aae92f/research/ramanujan_gilbreath_three_rail_reverse_decoder_20261215.md) rather than replacing it.

## Exact aliases to no subtraction

A positive history aliases V=1 modulo 2^s, s>=1, only if V>=2^s+1. If this first alternative lies in the candidate interval (hence s<=J−2), strict monotonicity makes it cheapest. Substitution in the exact charge gives
```
Bcharge(2^s+1) = (K−s−1) 2^s − 2.
```
The lower j<=s contribute zero after subtracting 1; at j=s+1 the distance is 2^s−1; all higher distance terms equal V. Consequently the first possible excess is
```
E = b+d + (k−s) 2^s − 2.
```
Whenever this equality lies in the stated band and V is within its rail range, it is attained: take exactly the penultimate history of V=2^s+1, and take the left and last rails and all other nodes plus. Then the B charge is exactly the displayed one, and the A charge V−1 fits because every positive penultimate charge is paid at least once in B and A starts no higher (a+kb+1<=b+k+d+1 for the permitted c=1 colors). If no alternative V lies in the coarse candidate range, aliasing is already impossible. For b=d=0 the first three thresholds are 2k−4, 4k−10, and 8k−26 for precisions 2,4,8. The middle one agrees with the earlier mod-four witness. These are thresholds for the *model's* normalized terminal V, not for arbitrary earlier-row residues or prime occurrences.

The formula and monotonic interval were checked at 971,763 candidate odd V's through k=121. It is also an exact example of a Takagi-like charge on a finite dyadic ladder, complementary to the [Pascal mask slope atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f8a89e323b5d5f208771d0967029c59a2a877ea2/abstract-concepts/pascal-mask-takagi-slope-and-five-color-widths.md). The shared shape does not turn a mask count into a prime frequency, or a warm-wall screen into a wall proof.
