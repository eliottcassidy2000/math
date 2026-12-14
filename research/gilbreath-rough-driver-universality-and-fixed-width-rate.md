# Rough fresh-driver laws have the same reset limit and a fixed-width rate

This strengthens [Cauchy's smooth-bias universality](https://github.com/eliottcassidy2000/math/commit/d3e673778f1084952066cf2ec8b4be0aaf10941b). Fix 0<α≤β. For each C, let fresh iid E have probabilities α/C≤p_e≤β/C at *every* integer e=0,…,C. There is no smoothness and the mass tables may oscillate on each site or as C varies. Write μ_C=E[E]. If μ_C/C→μ, then a growing parity-interval width inside the cap again yields T_C/C ⇒2μ W, with W the uniform-driver limit. For fixed half-width k, the entire discrete clock is within O_{k,α,β}(1/C) in total variation of the following chain from k: at radius i make a marked jump to j<i in each tick with probability r_{i,j}/(2μ_C), otherwise wait. Here r_{i,j} is the number of integer offsets causing that decrease, as in the uniform model. For C large relative to i this is a legitimate probability kernel. The actual entrance center can be arbitrary.

## The shift belongs on the stationary weights

Use the unrestricted center chain x↦|x−E|. Put q_x=P(E≥x), with stationary weights π(0)=q_1/(2μ_C), π(x)=(q_x+q_{x+1})/(2μ_C) for x≥1, from the cited telescope. Extend π by zero outside the cap. Its total variation as a sequence, Σ over x of |π(x+1)−π(x)|, is O(1/C): on x≥1 it is monotone, and the boundary jumps are O(1/C) since μ_C≍C. For any fixed offset t, moving the shift from the driver to the weight gives
```
|Σ_x π(x) p_(x+t) − Σ_x π(x) p_x|
 ≤ (β/C) Σ_x |π(x−t)−π(x)| = O(|t|/C²).
```
Use p_e=0 outside the cap. Thus all the fixed relative hazard offsets have the same stationary rate to O_k(C^-2), regardless of oscillations of p. Dropping the illegal-center strip of width k at the two boundaries changes the rate by O_k(C^-2). The exact unshifted telescope gives q_1/(2μ_C)=1/(2μ_C)+O(C^-2).

## Condition on surviving rather than discard a mixing block

Uniformly in x, the midpoint kernel P minorizes a fixed positive multiple of the uniform law on 0,…,floor(C/2): for y in that set at least one of x+y or x−y is in the cap and yields y. Let η_t be the conditional center law after t ticks without a shrink. Its one-step update applies the killed kernel and renormalizes. It differs from η_t P in total variation by O_k(1/C), since only 2k−1 driver slots can shrink at width k. Hence TV(η_t,π)≤ρ^t+O_k(1/C) for a constant ρ<1 depending only on α, by the contraction of P. The conditional jump hazard of type j therefore differs from r_{k,j}/(2μ_C) by O_k(ρ^t/C + C^-2), since the individual hazard function is bounded by O_k(1/C).

Compare one actual wait and jump with the stated geometric marked wait, coupling each tick maximally while both clocks are running and no first mismatch has occurred. Sum the per-tick errors weighted by the probability of still running. The geometric transient contributes O_k(1/C); the uniform O_k(C^-2) correction is multiplied by O_k(C) expected ticks because the actual total hazard is always at least α(2k−1)/C. This proves O_k(1/C) total variation for the first wait/jump, and iteration over at most k strict jumps proves the full fixed-width bound, uniformly in the random center at each jump.

Above large fixed width K, the original dyadic-band argument only uses the pointwise lower bound α/C and gives O(C/K) expected travel time to a width between floor(K/2) and K. Combine it with the fixed-width marked limit, then let K grow. For example, normalized masses proportional to 1+(−1)^e/2 have gross oscillations at all caps but the same limit as uniform, since their means divided by C still tend to 1/2. The proof deliberately does not apply to sparse driver palettes or assert independence of primes.
