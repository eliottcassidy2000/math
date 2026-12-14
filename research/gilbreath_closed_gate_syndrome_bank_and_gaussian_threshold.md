# A syndrome bank with polynomial savings and a sharp mixture threshold

In the [closed-gate repetition model](https://github.com/eliottcassidy2000/math/blob/b70fff68479beebf5ea8e14dd1ceaa19137430ad/research/gilbreath_closed_parity_finite_repetition_saturation.md), inverse Pascal converts R full future periods at a dyadic cut N into R independent noisy readings of each of N old parity bits. Write p in (0,1/2) for the crossover probability (complement the readings if the original crossover exceeds 1/2). Banks can contain arbitrary future laws, including the hypothetical closed all-zero word. Let D=(1−2p) log((1−p)/p) and σ=2 sqrt(p(1−p)) log((1−p)/p), in nats.

The odd-weight bank saves a factor two. One syndrome constraint with several bits can save a polynomial factor instead. For any dyadic s dividing N, there is a common bank of size 2^N/s such that every history outside the bank has approximation TV exactly
```
(1/2) E |(L_1+...+L_M)/M − 1|,    M=N/s,
```
where the L_i are iid likelihood ratios of flipping one old bit in R repeats under the unflipped target law. Every history in the bank is exact. As M→∞, this yields vanishing uniform error if RD≤(1−δ) log M for fixed δ>0. Moreover if R→∞ and
```
(RD − log M)/(σ sqrt(R)) → z,
```
the TV at every omitted history converges to Φ(z), the standard normal distribution function. This is the exact transition profile of this construction, not proof of the optimal full-bank threshold.

## Build the common bank

Let s=2^r. Assign each coordinate one label in F₂^r, with every label occurring exactly M times, including zero. Define the syndrome of a word x as the sum of the labels of its 1-coordinates. Retain precisely the laws with syndrome zero; the map is surjective and the kernel has 2^N/s words. For a word of nonzero syndrome a, flipping any of the M coordinates labeled a moves it into the bank. Mix those M laws equally. Each changes a different coordinate, so under the target law their likelihood ratios are iid, proving the formula. This works uniformly for every syndrome and does not require choosing a new latent bank for each target. A circular relabeling of syndromes is irrelevant; the necessary fact is exact multiplicity M per label. For example choose s near N^β by dyadic rounding. If RD is at most (1−β−η) log N, fixed η>0 and 0<β<1, the bank is smaller by order N^β, with vanishing TV.

## The transition window

Write Q for the chosen mixture, P for the unflipped product law, and t±=log M±w_R, where w_R→∞ but w_R=o(sqrt(R)). For the upper bound, truncate L at e^(t−) by setting it to zero beyond the threshold. Its second moment is at most e^(t−), so the sample mean's mean absolute centered deviation is at most exp(−w_R/2). The effect of truncation on half the absolute deviation from one is at most the lost first moment, which by change of measure equals the probability under the flipped coordinate that log L>t−. Under the flipped law log L is a sum of R iid terms taking the values ±log((1−p)/p), with mean RD and variance R σ². Thus the limsup is at most Φ(z) by the ordinary central limit theorem. For the lower bound, use the event max_i log L_i>t+. Under P it has probability at most M exp(−t+)=exp(−w_R). Under Q it occurs whenever the planted flipped coordinate exceeds t+, a probability tending to Φ(z). This gives the matching liminf. The below-threshold claim also follows directly from a linear-in-log-M cutoff with the variance estimate used by the earlier half-bank proof.

The [closed-history singularity atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/355b15d411958bae8f37a84d757b7c06ee8fa6a0/abstract-concepts/gilbreath-closed-parity-finite-repetition-saturation.md) used one parity check; the multiple checks here control exactly the number of one-flip repairs per history. This is the fixed-cut iid model, not online memory, unconditional simulation, or a prime-gap model.
