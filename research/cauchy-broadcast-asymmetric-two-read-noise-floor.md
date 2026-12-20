# Sharp two-read feedback gain with a positive transition floor

The no-floor [global star optimum](https://github.com/eliottcassidy2000/math/blob/f4817324ac832213b552e66c67b5c157726bb3af/research/cauchy-broadcast-asymmetric-two-read-global-star-bound.md) is a supremum under strict positivity. If every transition probability must be at least a prescribed epsilon in [0,1/2], the exact maximum is attained and is

    (sqrt(2−2 epsilon)−1)²/2.

The model is any finite fair-root star of conditionally independent binary leaves, with at most two distinct reads. This complements [Heraclitus's starter-specific unconstrained envelope](https://github.com/eliottcassidy2000/math/blob/592c029cf0863af086fb0d4cdaef70eb139ca61f/research/heraclitus-asymmetric-broadcast-star-sharp-two-read-gap.md).

## Upper bound

Orient the starter A so x=P(A=1|0)≤y=P(A=1|1), write d=y−x, and put b=1−2 epsilon. All channel contrasts are at most b. A deterministic policy uses B on A=0 and C on A=1. If either branch gives no improvement over A alone, the best fixed pair already matches the policy. Otherwise write t for the larger contrast of B,C. The unconditional branch improvements g_0,g_1 are positive and obey

    g_0 ≤ ((1−y)t−d epsilon)/2,
    g_1 ≤ (x t−d epsilon)/2.

For the first inequality the exact doubled gain is (1−y)(v−u)−du when B=(u,v); apply u≥epsilon. The other branch uses 1−P(C=1|1)≥epsilon. The adaptive gain G over the best fixed pair is at most min(g_0,g_1), and also at most the adaptive success minus (1+t)/2, the stronger continuation's singleton accuracy. Hence

    G ≤ min((1−d)t/4−d epsilon/2, d(1−t)/2−d epsilon).

The two lines cross at t=2d(1−epsilon)/(1+d), which lies in [0,b] because d≤b. The value there is d(b−d)/(2(1+d)). Maximizing over d∈[0,b] gives d*=sqrt(1+b)−1, and value d*²/2.

## Witness

Choose A symmetric of contrast d*, and take continuation channels

    B=(epsilon, epsilon+t), C=(1−epsilon−t,1−epsilon),

with t at the crossing value for d*. In the branch selected by A, each continuation improves the corresponding root decision. On the unselected branch its remaining comparison is an exact tie because t(1+d*)=2d*(1−epsilon). Therefore AB and AC each obtain just one branch's positive gain. BC has singleton accuracy (1+t)/2: its opposite-sign transcripts have equal likelihood and cancel in the accuracy difference. The fixed options all meet the stated upper bounds, proving attainment.

For epsilon=1/8, for example, the optimum is (sqrt(7)/2−1)²/2, about 5.21 percentage points. No conditionally dependent tree claim follows.
