# Unequal carry runs give a sharper intermediate tower obstruction

The [symmetric run-entropy staircase](https://github.com/eliottcassidy2000/math/blob/3bf744e8f6028467a391c5a993eab3228363488c/research/gilbreath-power-four-intermediate-tower-run-entropy.md) uses the fact that an arc may not admit long runs of both carry signs. By charging the first allowed carry of the opposite sign, one can constrain the **two runs separately**. This gives a new tier strictly between the comparable-height period-two result and the second-power Farey bound.

For integer r≥3 put

    Δ_r = (4^r−1)/(4^(r+1)−1),     t_r = (4^(r+1)−1)/(8·4^r+1).

Let β_r>1 solve (sum_{j=2}^{r} \beta_r^{-j}=1), and put (d_r=\log_4\beta_r). If the height Q=4^(k−1) satisfies

    liminf log(Q)/log(n) > 1/(1−d_r),

then the least common center for n-entry four-phase rails with amplitudes
1,4,…,4^(k−1) satisfies

    liminf log(g_min)/n ≥ t_r.

The same implication holds with (Q≥n^{1/(1-d_r)}(\log n)^C) and
(C>1/(1-d_r)). This refines the lower envelope, not the global CRT upper bound.

At r=3, (eta_r) is the plastic constant (root of (x^3=x+1)), giving a height-power threshold about 1.255 and a forced exponent (85/171≈0.49708). By r=4 the exponent is already (341/683≈0.49927). The sharp period-two threshold from the [previous arc classification](https://github.com/eliottcassidy2000/math/blob/bde64a08311c059756369c8c41bea058a6ef014b/research/gilbreath-power-four-period-two-and-farey-tower-obstructions.md) is (21/43≈0.48837) for heights merely exceeding n. The new tier tends to 1/2 before the symmetric staircase takes over.

## Exact span needed by one long sign run and one opposite input

Write the small lifted positions in [-a,b], with a+b=δ. The signed recursion is (x_{j+1}=4x_j-\varepsilon_j/2). A run of r positive inputs forces, by backwards iteration from its last input,

    4^r b + a ≥ (4^r−1)/6.

If the word also contains any negative input, not necessarily adjacent to the run, then (b+4a≥1/2). Multiply this by ((4^r−1)/3) and add to the first inequality. The coefficients of a and b become equal, giving exactly δ≥Δ_r. Reflection gives the corresponding statement for a long negative run. This span threshold is attained by the orbit with itinerary (+^r-) repeated: take the endpoint b as the first positive state, apply r positive steps to reach −a, and the next step returns to b. The equations (4^r b+a=(4^r−1)/6) and (b+4a=1/2) are the equality system. The positive states decrease while retaining positive sign, with the last one equal to (1/2−a)/4, so the itinerary is genuine.

## The sharpened carry entropy and the prime grid

For δ<Δ_r<1/4, a mixed itinerary cannot have a run of r of either sign. In addition, it cannot have both ++ and --: the two length-two inequalities (16b+a≥5/2) and (16a+b≥5/2) would imply δ≥5/17. Therefore one sign is isolated, while runs of the other have lengths in 1,…,r−1. After at most two incomplete end blocks, the word is a concatenation of blocks of lengths 2,…,r, choosing only those lengths; for example (-,+,ldots,+). The number of words is (O_r(\beta_r^k)) by the recurrence for these compositions, plus two constant-sign words. This replaces a symmetric r-step Fibonacci count by the smaller unequal-run count.

Keep a power-four prefix Q' at most comparable to n² if Q is taller. Each permitted carry word confines the initial phase to an interval of length O(1/Q') by backwards affine recursion, and there are (O_r(Q'^{d_r})) such intervals. Reduced fractions with denominators ≤n are at least n^(−2) apart. The number of distinct possible prime denominators in these phase windows is (O_r(Q'^{d_r}(1+n²/Q'))=o(n/\log n)) under the claimed growth. At every other prime below a fixed fraction (t<t_r) of n, the available finite arc scale (3/4−n/(4p)+O(1/p)) is smaller than Δ_r. That prime must divide g. The prime number theorem, followed by taking t up to t_r, gives the asserted lower exponent. As usual all these statements concern wheel admissibility, not actual simultaneous prime runs.
