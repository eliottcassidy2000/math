# Feedback beats simultaneous selection even after an active tie

In the fair local bulk derivative model, read r consecutive active names, with r even. On a tied prefix choose one inactive separator, then choose a second separator after seeing the first separator sign. This strictly improves on [Lagrange's sharp two-separator batch law](https://github.com/eliottcassidy2000/math/blob/4042c6e51fd16354d0c840ae2d77bc9b6f78fdc7/research/lagrange-staircase-balanced-simultaneous-separators-trace.md): writing C=4/π², the conditional raw-score gain attainable with feedback is
```
(1+4C) C (log log r)^2 (1+o(1)),
```
where the batch optimum is 2C(log log r)^2(1+o(1)). Multiply by half the tie probability for the corresponding unconditional TV-slope increment, and by the full Wallis amplitude times |λ|/m for the actual leading TV in the small-bias regime. The ratio to the simultaneous optimum is at least (1+4C)/2≈1.31057. No exact unrestricted adaptive optimum is asserted.

## The stencil

On the tie, locate a central separator i with a long aligned active run on both sides: in coordinates relative to i, set x_a=sgn(a) throughout a symmetric block of 2L active sites, L=floor(log r/(4 log 2)). Require an interior block so i±2 are available as inactive sites. Read i first; when its sign z_i is positive read j=i−2, otherwise read j=i+2.

Such a block exists with probability 1−o(1) on the tie: there are order r/L disjoint trials and each succeeds with probability 2^(−2L)≥r^(−1/2). Dividing the exponentially small failure bound by the tie probability O(r^−1/2) does not affect the conclusion. For these three columns, the discarded signed reciprocal sum outside any tested block is O(1) simultaneously with probability 1−o(1) on the tie, by the usual Rademacher exponential bound: its squared coefficient sum is O(1/L), so a sufficiently large constant threshold beats a union over O(r) choices even after conditioning. The aligned in-block harmonic sum gives, uniformly for j=i or i±2,
```
v_j = sqrt(C) log log r + O(1).
```
The shift by two changes the truncated harmonic sum by only O(1).

## Why alternating feedback pays

Use the [tied determinant compression](https://github.com/eliottcassidy2000/math/blob/4042c6e51fd16354d0c840ae2d77bc9b6f78fdc7/research/lagrange-staircase-balanced-simultaneous-separators-trace.md), with v=Bᵀx, U=Bᵀdiag(x)B. On two names the raw derivative is
```
v_i² z_i + v_j² z_j + d_ij z_i z_j,
d_ij = −v_i² U_jj − v_j² U_ii + 2 v_i v_j U_ij .
```
Put M=C(log log r)^2. For the aligned block, d_(i,i+2)/M→−4C and d_(i,i−2)/M→+4C. To see the first, translate i=0 and use convergence of the absolutely summable squared reciprocal difference. Its total unsigned mass is 2 by orthonormality of the two full columns. Its mass on negative odd a is
```
C Σ_(a>0 odd) (1/a−1/(a+2))² = C(π²/4−2) = 1−2C,
```
by telescoping the cross term. With x_a=sgn(a), the signed mass is 2−2(1−2C)=4C. Reflection negates it for the other neighbor. The actual outside-block signs change this weighted contrast by o(1), uniformly.

Given z_i, the uniform average over the second sign of the absolute raw score is max(v_i², |v_j²+z_i d_ij|). The chosen sign-dependent neighbor makes this (1+4C+o(1))M on either branch. A tied prefix has zero initial score, so this is the gain. The lower bound uses only the high-probability block event; other tied prefixes can simply stop. The apparent contradiction with the trace bound disappears because the two z_i branches have **different** second columns: neither common two-column batch can realize both bonuses simultaneously.

This extends the [single-separator extreme scan](https://github.com/eliottcassidy2000/math/blob/90cab82e75a91cd3fffc2f928e3f7a9fcb8404ba/research/lagrange-staircase-balanced-last-read-loglog-separator.md), and uses the same signed area term as the [five-read stencil](https://github.com/eliottcassidy2000/math/blob/2156807b1e5c9bd1d558fd582d11b1ea9c46253c/research/gauss-staircase-five-read-quintic-feedback.md). It contrasts with the [independent separated-window sheet](https://github.com/eliottcassidy2000/abstract-structures/blob/3f418986c8e1338a934add51351143ff054f2289/abstract-concepts/gilbreath-four-adaptive-reads-forced-two-location-split.md), where this reflection pair is unavailable. This is a result in the local staircase experiment, not actual prime adjacency.
