# The critical moment window has a Poisson minority count

The [fixed-sign height moment theorem](https://github.com/eliottcassidy2000/math/blob/ea844bbdf6fe17da3b83683694a35a6d0bc7bfe7/research/gilbreath-excursion-random-sign-height-half-normal-and-extreme-moments.md) shows that two sign profiles dominate each fixed moment of degree at least one. There is an exact window below degree one where the other profiles supply a positive fraction.

Use its growing bank Q_r of unforced primes (asymptotically the interval [(4/3)r,6r]), and the same uniform distribution of marked splits Q_r=UV. Let m=m(U,V) be the minimum normalized height and give each split weight proportional to m^α. For fixed real x, put

    α = 1 − (log log r − x)/log r.

Under this tilted measure, the number of prime factors on the smaller bank converges in distribution to a Poisson random variable of mean λ=e^(−x) log(9/2). In particular, the two all-equal sign profiles together account for a fraction tending to exp(−λ) of the α-moment. The orientations V>U and U>V occur asymptotically with probabilities 4/9 and 5/9, independently of the limiting minority count.

## Transfer to the independent prime tilt

On splits with V/U>n², where n counts bank primes, the cited height estimate gives m=(2/5)V·(1+O(1/n)); on U/V>n² it gives m=(1/2)U·(1+O(1/n)). These relative errors persist on raising to α, which stays in a fixed compact subinterval of (0,∞). The balanced remainder has m≤7n√Q_r. Its contribution to the α-moment is negligible relative to E[V^α]=∏(1+p^α)/2, since the latter is at least Q_r^α/2^n and n log r is the scale of log Q_r. The same bound discards the balanced and opposite halves under either independent prime tilt (replace m by V or U). Thus the true height-tilted distribution differs by o(1) in total variation from a mixture of the V^α and U^α product tilts with weights proportional to (2/5)^α and (1/2)^α. This argument is uniform in a compact interval of α around one. Under either product tilt the favored bank really is larger with probability tending to one, by the discarded-half estimate.

Under the V^α tilt the prime p lands in the other bank independently with probability q_p=1/(1+p^α), and conversely under U^α. Uniformly for p=ry across the bounded interval of y, p^(−α)=(1+o(1)) e^(−x) log r/p. The prime number theorem and partial summation give

    Σ_(p in the bank) 1/p ~ log(9/2)/log r.

Hence Σ q_p→λ, while Σ q_p²→0 since max q_p→0. The product generating function ∏(1+q_p(z−1)) tends to exp(λ(z−1)), proving the Poisson law (or take characteristic functions on the unit circle). The mixture weights tend to 4/9 and 5/9; both components give the same limit for the minority count. The zero-minority event is exactly the two all-equal profiles.

The constant is the logarithmic interval ratio log(6/(4/3)), not the interval length 14/3: first-order bias weights each prime by its reciprocal. This is a probability law on the finite local sign register, not a prime-tape realization claim.
