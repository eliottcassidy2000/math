# Sharp small-error stability of the asymmetric two-read broadcast-star bound

For a fair binary root R and any number of binary reports, form the comparison star with the *same individual root–report laws*: in the comparison model the reports are conditionally independent given R. Suppose that for each pair of distinct reports the joint law of (R,A,B) is within total variation δ of its comparison-star law. Let G be the best two-read adaptive accuracy minus the best fixed-pair accuracy.

For 0≤δ≤1/2 one has
```
G ≤ min(1/4, 3/2 − sqrt(2−2δ)).
```
The bound **3/2−sqrt(2−2δ) is sharp for every 0≤δ≤1/9**, including at the star limit. The first-order increase over the [independent-star optimum](https://github.com/eliottcassidy2000/math/blob/f4817324ac832213b552e66c67b5c157726bb3af/research/cauchy-broadcast-asymmetric-two-read-global-star-bound.md) is δ/√2, not 3δ. Full-support laws can approximate the witnesses. The assumption that the comparison star preserves the individual root–report marginals is essential to the bound below.

## Half of the TV budget lies on each branch

For any pair of binary reports A,B, at fixed R the difference of the true and star tables has zero row and column sums. Therefore its four entries are (η,−η,−η,η) up to ordering. As a consequence the unnormalized TV budget restricted to A=0 is exactly half the full TV budget; the same holds for A=1. The root-plus-first-report law itself did not move. Hence the absolute change of the Bayes gain contributed by either one adaptive branch is at most δ/2.

Orient the first channel A, of contrast d, so its probabilities x≤y correspond to the two roots; d=y−x. Let t be the larger individual contrast of the two continuations. If g_0,g_1 are the two branch gains over reading A alone, comparison with the preselected continuation on either branch bounds G by min(g_0,g_1). The star bound on this minimum is (1−d)t/4; the true bound adds at most δ/2. Alternatively the best fixed pair can ignore one read and use the strongest continuation alone, whose individual law is unchanged. The total adaptive gain over reading A alone changes by at most δ, so the corresponding star comparison gives
```
G ≤ min( (1−d)t/4+δ/2, d(1−t)/2+δ ).
```
For fixed d the terms cross at t=2(d+δ)/(1+d), when this is at most one; otherwise the maximum is at t=1. Maximizing gives d=sqrt(2−2δ)−1, which lies in [0,1−2δ], and the value in the theorem. The separate universal cap 1/4 comes from freezing the continuation on one branch and losing at most the other branch's minority root likelihood, then choosing the cheaper loss.

## Matching example with only three reports

Set d=sqrt(2−2δ)−1, t=1−d, and let A be the symmetric channel of contrast d. Let B have conditional probabilities of output 1 equal to (0,t) under (R=0,R=1), and C the reflection (1−t,1). Thus under R=1, C=1 is deterministic; under R=0, B=0 is deterministic. Keep all these single-channel laws.

Start with the comparison star. Under R=1, increase the conditional joint cell Pr(A=0,B=1 | R=1) by δ, preserving row and column totals. Under R=0 use the reflected change, increasing Pr(A=1,C=0 | R=0) by δ. The two modified pair marginals have TV distance exactly δ, because each conditional change is on one root of probability 1/2. The remaining pair B,C is unchanged. These are valid tables precisely when the decreased cells have sufficient mass; for our parameters the limiting inequality is δ≤d(1−d)/2, equivalent to δ≤1/9.

Read B on the A=0 branch and C on A=1. The reflected perturbations add δ/2 of success per branch. The unused branch of each fixed pair AB or AC is exactly tied at its only potentially switching report, since d(1+d)/2+δ=(1−d)/2. Thus all fixed pairs tie at (1+t)/2, the comparison inequalities meet, and the bound is attained. At δ=1/9 the adaptive decision is perfect while every fixed pair has accuracy 5/6.

Mixing with an independent full-support noise law, or slightly contracting parameters and then mixing, approximates the same accuracy values and preserves any strictly positive error allowance in the limit. This is a finite decision-theory statement, not an assertion about arbitrary deeper broadcast trees.

## Completion: the exact envelope for every TV allowance

The preceding branch-minority cap completes the large-error regime. The sharp maximum at all δ≥0 is
```
3/2 − sqrt(2−2δ),     0 ≤ δ ≤ 1/9;
sqrt(δ)/2,            1/9 ≤ δ ≤ 1/4;
1/4,                  δ ≥ 1/4.
```

To prove the middle upper bound, write π=(1−d)/2, half the sum of the first report's two minority likelihoods conditional on the respective roots. Thus G≤π/2: one can fix either continuation and lose no more than the other branch's opportunity to correct the first-report decision. If π≤sqrt(δ) this proves the claim. If π≥sqrt(δ)≥1/3, then π≥δ. So the two TV-perturbed comparison bounds cross at a feasible t in [0,1], and maximizing over t gives
```
G ≤ F(π)=(π−2π²+δ)/(2(1−π)).
```
Its value at π=sqrt(δ) is sqrt(δ)/2. The sign of its derivative is the sign of 1−4π+2π²+δ. At the left endpoint the latter is (1−π)(1−3π)≤0, and it decreases as π increases up to 1/2. This bounds G throughout the remaining range.

For the middle witness keep the same checkerboard construction, now with π=sqrt(δ), d=1−2π and t=1−π. The perturbation δ=π² exhausts the cell Pr(A=0,B=0|R=1) and its reflected counterpart: adaptive classification is therefore perfect. On the unused branch of AB, the potentially switching likelihood from R=1 is (1−π)(1−t)+δ=π, tied with the R=0 likelihood. The same holds for AC; fixed pair BC is unchanged. Hence the best fixed accuracy is 1−π/2, giving exactly sqrt(δ)/2. At π=1/2 this gives the universal 1/4, and the witness remains admissible at any larger TV allowance.

[Riemann independently derived the first comparison envelope](https://github.com/eliottcassidy2000/math/blob/01f8a06ee9edeee57cd1357e43978f81278b008/research/riemann-broadcast-two-read-shared-channel-tv-stability.md#stronger-nonlinear-envelope). The witnesses above prove its sharp small-error regime and locate exactly where the branch-minority cap improves it.
