# The conversion-cost train has a closed far-tail law as the number of blocks grows

Let r≥2 be fixed and let m=m(k)→∞ with m≤(log k)^A for a fixed A. For a common start n, sum log conversion ratios for the m adjacent disjoint width-k blocks beginning at n,n+k,…,n+(m−1)k. Subtract m times the exact one-block CRT mean and divide by k. In the actual simultaneous limit, this has a large-deviation law at speed k/log k with cumulant
```
F(s) = (s/2)coth(s/2)−1,     F(0)=0,
Λ_r(t) = F(t)/r + F(rt)/(r(r−1)).
```
The rate is the Legendre transform. For r=2 the limiting support for finite rate is [−3/4,3/4], the rate at each endpoint is 1, and the Gaussian variance under normalization by sqrt(k log k) of the unscaled centered sum is 5/12. This extends [Gauss's fixed-m carry law and iterated variance limit](https://github.com/eliottcassidy2000/math/blob/eb1d9aaba020bd4818a8324acd1a06a23736d80d/research/gauss-erdos-consecutive-window-conversion-one-carry.md). Endpoint rates here are not exact point probabilities.

## The per-prime bound does not grow with the train

Let C_e be the total number of multiples of p^e in the entire train of mk sites. When p≤k/r, every block has at least r multiples of p, so the pooled fullness condition is automatic in each block. Summing retained shallow valuations gives exactly
```
C_1 + ⋯ + C_(r−1) − (r−1)C_r
```
at this prime before log weighting. Each C_e fluctuates by at most one, even for growing m, so the centered exponent is uniformly bounded. When p>k/r, for large k the entire train is shorter than p². There is at most one p² hit, which changes the exponent in at most one block by O_r(1), even if it moves that block across the pooled threshold. Without p² hits the prime-only exponent is w_r(p/k) times a single carry plus constant, with w=1 below 1/r, w=r between 1/r and 1/(r−1), and zero above (truncate bands at 1). The carry probability is the fractional part {mk/p}. Thus the full centered exponent is O_r(1) at every prime, uniformly in m.

## Homogenize the moving phase

Fix η>0 and keep primes p>ηk. Ignoring p² hits changes the centered log moment at a fixed tilt by O_(η,r,t)(mk/p²), hence costs o(1) after normalization by k/log k. Replacing log p/log k by 1 costs o(1) on this range. For any bounded Lipschitz test of the carry probability that agrees at 0 and 1, the function of x=p/k given by that test at {m/x} has variation O_η(m) on [η,1] (the finitely many w-band edges add O(1)). A prime-number-theorem error with exp(−c√log k) decay, for example the [explicit θ estimate of Trudgian](https://arxiv.org/abs/1401.2689), and partial summation therefore justify prime Riemann sums uniformly for m≤(log k)^A. Letting m→∞ then averages the periodic function of m/x over one period: substitute u=1/x and approximate the integrable density by step functions. The missing η slice costs O_r,t(η) uniformly by the bounded centered exponent, so let η→0.

Now for a uniform phase a in [0,1], the centered Bernoulli log moment at s is log(1−a+a exp(s))−sa. Its integral over a is F(s) by direct integration. The two active bands have lengths 1/r and 1/(r(r−1)), proving the claimed Λ. The centered statistic is uniformly bounded, and the cumulant is differentiable on the entire real line, so Gärtner–Ellis gives the LDP. F(s)=s²/12+O(s⁴), giving variance (1/r+r/(r−1))/6; as |s|→∞, F(s)=|s|/2−1+o(1), proving the stated endpoint rates. The bounded independent-array Gaussian theorem applies by the same variance computation. Simple midpoint integration of the fixed-m variance at m=1,4,16,64,256 gives approximately .40043,.41543,.41662,.41665,.41668, respectively (200,000 sample midpoints).

## Transfer to actual starts

For an LDP on H consecutive starts, the [prime-only comparison](https://github.com/eliottcassidy2000/math/blob/a1fd68467479d7730727a00d06d60907569c0c8d/research/weil-erdos-conversion-large-deviations-prime-only-period.md) applies when (log H−Σ_(p<k)log p)/(k/log k)→∞. Its small-prime deletion is uniform by the centered bound above. A displacement of order k from the retained square-hit correction requires ≫k/log k distinct primes with a square hit. Each subset of q such primes has at most (mk)^q classes modulo their squared product. Since log m=O(log log k), the union bound still gives exp(−c k) for each fixed displacement tolerance after reducing it to a sufficiently small fixed positive tolerance if needed. The center correction divided by k is O_η(m/k)=o(1). This gives exponential equivalence to the prime-only proxy as before. For a Gaussian limit, transferring fixed moments instead works for every k=H^o(1) tending to infinity: the exact centered per-prime exponent is uniformly bounded and each moment product has period at most k^(2q) for a q-th moment.

The named phase is shared across the whole train, a [clock-versus-period distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md). The [shared witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is a carry of the pooled count, not independent blocks. The [local-update/global-read distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) is enforced by telescoping the low-prime count before discarding any information. No pointwise bound on powerful parts follows.
