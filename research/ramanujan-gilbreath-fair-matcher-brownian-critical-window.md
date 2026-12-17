# Critical-length fair strips have a Brownian switching law

The [finite-strip theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5043ae7ff008a1315b630560b0908991e08ed687/research/gilbreath-fair-matcher-finite-strip-resolution.md) resolves the quadratic reward when Nλ² grows. At the threshold Nλ²→α² in (0,∞), the raw order-one remainder is not negligible: it has an explicit nonstationary limit. This concerns the fair-residue benchmark, not a stochastic assumption about primes.

Use N original gaps (N+1 sites), let M_N(λ) be best retained-site count minus λ times parity mismatches, with free initial phase, and define G_N=M_N−(N+1−λN/2). Let B be standard Brownian motion. Reflect αB on [−1,1], starting at zero:
    
    X_t = α B_t + L_t − U_t,

with nondecreasing lower/upper regulators L,U pushing only when X is at −1,+1 respectively. Then

    G_N  →  G_α = (L_1+U_1+|X_1|)/2        in law and in mean.

Relative to the **best take-all phase on the same tape**, the limiting improvement is instead G_α−α|B_1|/2, and the Brownian motion is the same one in both terms. Its limiting mean is the expression below minus α/√(2π). The law also gives a transfer criterion: any signed tape obeying the corresponding functional CLT has the same law with α multiplied by the limiting standard deviation. A functional CLT alone gives distributional convergence; mean convergence additionally needs uniform integrability. In particular the symmetric Markov benchmark in [Weil’s correlation audit](https://github.com/eliottcassidy2000/math/blob/c13c7515b374f21723cba796af00bd6ad39719e8/research/weil-gilbreath-weak-penalty-markov-correlation-and-prime-audit.md) substitutes the square root of a/(1−a). No such transfer is asserted for prime tapes.

## Why the limit exists at this scale

For iid fair residues the agreement signs Z_i against one fixed alternating phase are iid fair. Use the [signed-switch comparison, including merged-gap error](https://github.com/eliottcassidy2000/math/blob/33ad6dbce512447388c04e0b0824fcb5b17daa0b/research/gilbreath-growing-wheel-saturation-exact-coefficient.md). Before taking any limit, that comparison sandwiches G_N between the two optimal scores

    max over σ of (λ/2) Σ σ_i Z_i − c·number_of_switches,   c=1+O(λ),

up to O(λ) endpoint terms. The retention term is exactly N+1−d, and there are N−d selected gaps, so there is no O(1) baseline loss in this sandwich. Any sign-switch pattern is realized on untouched gaps by deleting at its switches; discarded and merged gaps alter the agreement score by at most 3 per deletion and a bounded endpoint term. This is why the uncertain comparison cost varies by O(λ).

For a continuous driving path x the equivalent objective is half the signed sum of increments of x over a partition, minus c per switch. It is continuous under uniform convergence of x and c→1. Indeed in an optimum any two consecutive switches must enclose an increment of absolute value at least 2c; otherwise deleting that switch pair pays more than its increment contribution. The uniform modulus of continuity gives a strictly positive separation for such switches on the converging family, bounding their total number. On partitions of bounded size the score varies uniformly, and grid partitions approximate arbitrary partitions. Donsker and the squeeze now give the limiting switch functional at x=αB. The same argument transfers joint convergence with the unswitched terminal displacement.

For the regulator representation, keep two best scores A,B for the last sign, with optional paid sign changes allowed immediately after each step. A path increment z first adds z/2 to A and subtracts z/2 from B. If the difference then exceeds the permitted interval [−c,c], raise the lower score to the higher one minus c. Thus the difference is the driven reflected path, and the average score increases by half the total regulator. The maximum is the average plus half the absolute final difference. Piecewise-linear approximation gives the stated identity, using the [two-sided Skorokhod map of Kruk–Lehoczky–Ramanan–Shreve](https://arxiv.org/abs/0710.2977). The total regulator also converges here: switching between the pushed walls requires a full crossing, and consecutive opposite pushes have a time separation bounded below by the driving path’s uniform modulus of continuity. Between them the regulator is monotone, so its total variation converges with the regulator itself. The finite-strip bounded-differences estimate and bounded mean at Nλ²=O(1) give uniform integrability in the fair model.

## Explicit nonstationary mean

Applying Itô to X² gives E(L_1+U_1)=(α²−E X_1²)/2. The even Neumann modes on [−1,1] are cos(jπx), j≥1, with unit squared L² norm and value one at zero. Expanding |x| and x² gives

    E G_α = α²/4 + 1/6 − Σ_(j≥1) exp(−j²π²α²/2)/(j²π²).

The Fourier coefficient in the combination |x|/2−x²/4 is −1/(jπ)². At α=1 the mean is about 0.415938, versus about 0.016996 after subtracting the best take-all phase. For large α the mean is α²/4+1/6 plus an exponentially small correction. For small α it is asymptotic to α/√(2π); the critical benefit over the *best* take-all phase is smaller than the startup gain from picking that phase. The continuum coefficient 1/4 at long lengths is therefore not the whole critical-window prediction.

Checked the mean against the finite reflected-chain telescope at walls 64 and 128, with N=α²h². Entries are [α, wall-64 mean, wall-128 mean, Brownian series]:
`[[0.25,0.09963821987228028,0.09971122357191828,0.09973557010035818],[0.5,0.1994285385492391,0.1994655986787306,0.1994782854591488],[1,0.4152115202709614,0.41557815661896336,0.41593797646467084],[2,1.1602062480873918,1.1634240106230878,1.1666666663956033]]`.
This replay checks the reflected switch chain, not a replacement of the full matcher by that chain at finite N; the merged-gap sandwich is what transfers the limit.
