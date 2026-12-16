# Project 07: sharp split-place denominator interval for one-sided shifts

This continues the [fixed-place calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aa6907a765b71b28af19b8fa6dbdbb1a228fb1ae/sources/heraclitus_project07_conjugate_shift_exact_local_denominator.md). The [original Lean](https://github.com/Deicyde/alpoge-dec14/blob/0cb509cce46cf3c52b5514417d83a031936988ce/Arithmetic/project-07/src/P/M46702.lean#L65-L119) extracts the marked coefficient rho, takes b=−rho/(ck), translates by (b, conjugate(b)) and proves that the selected coefficient disappears. The assertion below prices that specific local translation; it is not in the cited Lean.

Let G=c(UV)^k+R over a discrete valuation ring, with c a unit, R integral of total degree below 2k, and k≥2. At a split place suppose −v(b)=d>0 and b' is integral. Write E for the least nonnegative integer such that multiplying G(U+b,V+b') by the uniformizer to exponent E makes all coefficients integral. Then

    k d ≤ E ≤ (2k−1) d.

Every integer in this interval is attainable by the actual normalizing shift, in one fixed quadratic field with conjugation-swap symmetry. In particular equal degrees, equal shift values, and an identical coefficient killed do not determine E.

Proof. Undo the integral translation in V, an integral automorphism in both directions, so E is unchanged. The coefficient of V^k at U=0 is the evaluation at b of the U-row p_k(U)=[V^k]G. Its degree-k unit leading term has strictly smaller valuation (−kd) than its other terms. This yields the lower bound in this integral chart. The binomial expansion for each input U degree gives the upper bound, since that degree is at most 2k−1. Thus a single marked row, not necessarily the constant coefficient, certifies the universal lower bound.

Sharp global family. Take K=Q(sqrt(2)), at the prime over 7 with sqrt(2)≡3. Given d≥1 take k=7^d, c=1, rho=(3+sqrt(2))^d. At this prime rho is a unit and its conjugate has valuation d; the roles reverse at the conjugate prime. The polynomial

    G0=(UV)^k + rho U^(k−1)V^k + conjugate(rho) U^k V^(k−1)

has exactly kd loss by the lower bound and the U degree limit. Adding 7^t (U^(2k−1)+V^(2k−1)) does not change rho or the translations. For 0≤t<(k−1)d, the constant term of the high U monomial after ignoring the integral V shift has valuation t−(2k−1)d<−kd; no other term can cancel it. The resulting loss is (2k−1)d−t. This exhausts the strict upper part of the interval. The same loss holds at the conjugate prime by symmetry, although the marked row rotates. The split slopes ±sqrt(2) differ by a unit at 7, so the unshifted model is also integral in the original rational x,y coordinates.

More generally, for two nonnegative denominator depths d≥e, a similar marked coefficient still forces E≥kd even if b' is nonintegral. Indeed the contribution of the leading term to [U^0 V^k] is c b^k. Every other term contributing has input degrees i,j with j≥k and i+j≤2k−1, so its denominator depth is at most id+(j−k)e≤(k−1)d. The elementary upper bound is max(k(d+e),(2k−1)d). The already-proved fixed-prime result is the exact endpoint E=2kd when d=e>0; a general sharp two-sided classification is not asserted here.

Transfers: the [Hermite inverse witness](https://github.com/eliottcassidy2000/absolute-shtuka/blob/74429c1b2181cce5195f0e3c8c3ebe59f5522fe8/sources/heraclitus_project03_skolem_exact_local_hermite_denominator.md) suggests inspecting the row rather than a scalar determinant; [integral marked flags](https://github.com/eliottcassidy2000/math/blob/67bd8ce06de5ddcbde19d76acdb317684eddd526/research/smoothing-poset-gauge-finite-prime-depth.md) explain why one allowed integral gauge preserves the loss; [first-hit affine carry](https://github.com/eliottcassidy2000/math/blob/06de830b321191efa362cbce5ce4a11ff5d52c87/research/collatz-split-compactification-survivor-boundary.md) supplies the independent marked-read lesson. None supplies a global shtuka or a global-section estimate.
