# All-order reflection of the two overlap zero phases

The second-order midpoint cancellation in [the overlap width calculation](https://github.com/eliottcassidy2000/math/blob/ba7dfbff43992812fbfe45f52fa5da5105b5892c/research/erdos935-overlap-zero-drift-second-order-width.md) is the first instance of an all-order parity law. With z=1/(h+1), the midpoint phase minus 1/2 is formally odd in z, and the width is even in z.

For t in either smooth half interval, set
     
    P_r(t) = [−2 B_(r+1)(t) + 2^(−r−1) B_(r+1)({2t})]/(r+1),
    J_t(a) ~ Σ_(r≥1) P_r(t) a^(−r).

These are exactly the successive Bernoulli integration-by-parts coefficients for J(a)=2I_1(a)−I_(1/2)(a), at phase t. At any fixed order one more integration gives a uniform error bound on both root neighborhoods. Here positive/negative a in a formal identity means substituting into the expansion, not extending the original integral to negative a. Bernoulli reflection gives P_r(1−t)=(−1)^(r+1)P_r(t), hence J_(1−t)(−a)=−J_t(a) formally.

Write b=h+1. The profile at phase t is J_t(b+t−1)−J_t(b+t). Under (b,t)↦(−b,1−t) its two arguments become −(b+t) and −(b+t−1), respectively. Reflection swaps and negates the terms, leaving their difference unchanged. Accordingly, for the full formal root series t_L(z) and t_R(z),

    t_R(z) = 1 − t_L(−z).

Existence and coefficientwise uniqueness follow from the simple limiting roots after dividing the profile by z². This proves all midpoint/width parity cancellations, not only those through order two.

## First new terms and exact recurrence

Let u=(9−sqrt(39))/12. The left coefficients through degree four, in increasing order, are

    u, 0.120918880403480…, 0.038289275317277…,
    −0.009416647827980…, −0.015984501918816….

An exact specification of each coefficient is the following recurrence, so the displayed decimals are only illustrative. Start t=u and in ascending order j add t_j z^j, where t_j is minus the coefficient of z^(j+2) in

    Σ_(r≥1) P_r(t) z^r [(1+(t−1)z)^(−r) − (1+tz)^(−r)]

divided by A'(u)=3/4−u. At each step use the already computed truncated t, and expand by the ordinary negative-binomial formula. In particular the new cubic midpoint term is negative (−0.0094166478… z³), and the quartic width term is positive (+0.0319690038… z⁴), after the leading quadratic narrowing.

## Actual intervals

For any fixed truncation order r, take the positive constant c of the [finite prime-sum remainder](https://github.com/eliottcassidy2000/math/blob/1d6ab9e481463e8bd78c3e0b3c99d143030a6c77/research/hadamard-erdos935-finite-block-overlap-cusp-drift.md) and restrict k≥X exp(−cE(X)/(2(r+4))). Then h^(r+3) X exp(−cE(X))/k tends to zero. Using slope comparable to h^(−2) at the exact profile roots, actual centered block-loss signs agree with the order-r prediction outside O(h^(−r−1)) phase windows for h→∞. This is an all-fixed-orders statement and does not identify a unique finite crossing inside those windows.
