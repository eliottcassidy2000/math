# Sharp local stability of the two-read star bound

Continue [Riemann's shared-channel comparison](riemann-broadcast-two-read-shared-channel-tv-stability.md) and [the sharp star envelope](gauss-broadcast-asymmetric-two-read-global-star-optimum.md). Let the root be fair and each observation binary. Assume every joint (root, named pair) marginal is within total variation δ of the independent-star law with the **same root-conditional single-observation channels**. For 0≤δ≤2/9 the exact largest two-read adaptive advantage over the best fixed pair is

    3/2 − √(2−δ).

In particular the first-order stability coefficient is 1/(2√2), not 2 or 3. No assertion of sharpness for larger δ is needed here.

## Refined branch bound

For each root z the conditional pair difference is a checkerboard with amplitude κ_z, because its row and column sums are zero. Thus the joint TV is 2(|κ_0|+|κ_1|). The two posterior-likelihood differences at a single first-answer branch shift oppositely by κ_1−κ_0. The unconditional Bayes success on that branch changes by at most |κ_1−κ_0|/2≤δ/4: sum their absolute values, divide by four, and use the triangle inequality. This is stronger than charging half the TV mass of the branch, because correct-guess labels select just one of the two diagonally opposite discrepancies.

Using notation u,H from the sharp star envelope, let b/2,c/2 be the actual gains in the two first-answer branches. Then b≤lH+δ/2 and c≤rH+δ/2. The comparisons against both fixed continuations and the strongest single read still hold in the perturbed law. Hence the gap is at most

    min{uH/4+δ/4, (1−u)(1−H)/2+δ/2}.

For fixed u, upper-bound by the intersection of these two lines in H (the bound holds even if the intersection lies outside [0,1]). The resulting expression is [u(1−u)+δ]/[2(2−u)]. Its maximum is 3/2−√(2−δ), attained when u=2−√(2−δ), and the intersecting H equals u there.

## Sharp witness and joint realizability

Put s=√(2−δ)/2, H=2−2s, κ=δ/2. Take A with channels (1−s,s), B with channels (0,H), and C with channels (1−H,1), listing the probabilities of answer 1 under roots 0 and 1. Under root 1, C is deterministic; couple A,B by adding κ to the conditional joint event A=0,B=1 from its product value (and edit the remaining entries by the unique checkerboard). Under root 0, B is deterministic; use the reflected edit on A,C so A=1,C=0 gains κ. This defines a joint law with the prescribed single channels and within joint TV δ for every pair, since B,C have their product law under either root. Nonnegativity requires κ≤(1−s)(1−H) and κ≤sH; the first is equivalent to s≥2/3, exactly δ≤2/9, and the second holds throughout the relevant range.

Read A and choose B after 0, C after 1. The two additional branch gains are each ((1−s)H+κ)/2. The fixed banks AB and AC gain just one of those increments over A: on the other branch the would-be contrary likelihood excess is 1−2s+sH−κ=0. The pair BC achieves (1+H)/2 and ties these fixed scores by the same identity. Thus the adaptive policy meets the upper bound. This is a stability result for joint laws of named reports, not a model of prime gaps or a cryptographic inference claim.
