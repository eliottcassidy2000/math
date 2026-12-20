# Optimal width probes for the rare-square pulse

Use [Shannon's fixed-horizon rare pulse law](https://github.com/eliottcassidy2000/math/blob/d6791b0b0da0832edd055701737325237a87d4d3/research/shannon-erdos935-maximal-square-log-time-path-law.md). On log-width interval [0,L] a read reports whether the repeated large-prime log mass is positive. Price a design by its success probability times log K in the limit. Let k be the read budget and r the required number of positive reads, 1≤r≤k. Define

    F(1,L)=1,
    F(j,L)=1+(j−1)(1−exp(−L/(j−1)))   for j≥2.

For fixed probes the optimal rare-event coefficient is **F(floor(k/r),L)**. If one may adapt future probes to earlier answers it is **F(k−r+1,L)**. Fixed probes use evenly spaced log-width clusters of r reads; adaptive probes use evenly spaced search times followed by r−1 immediate confirmations after the first hit. When widths must be distinct, these are suprema in the limiting design, approached by arbitrarily close but distinct times. These are designs for the single-pulse limit and require no assertion that intermediate positive readings are independent.

## Fixed-time formula

Let t₁≤…≤t_k. A pulse hits a contiguous run of the list. It covers the consecutive length-r block starting at i at intensity exp(t_i−t_(i+r−1)). The events that successive such blocks are covered also form a contiguous run. Counting the start of that run yields the exact coefficient

    Σ_(i=1)^(k−r+1) exp(t_i−t_(i+r−1))
      − Σ_(i=1)^(k−r) exp(t_i−t_(i+r)).

The original finite-time event has the same limit: the one-mark interval law gives each summand and distinct marks have negligible joint intensity. For r=1 this is 1+Σ_i(1−exp(−gap_i)). Concavity and an occupied span at most L give F(k,L), attained by using the full span with equal gaps if there are at least two reads.

For general r, color the probe indices cyclically modulo r. A positive run of length r meets every color, so success implies at least one hit on the smallest color class, which contains floor(k/r) probes. Its optimal intensity is F(floor(k/r),L) by the r=1 case. To attain the bound, take floor(k/r) equally spaced clusters of r reads each; the leftover probes do not prevent success. With distinct reads, approximate each cluster from inside [0,L] and use continuity of the formula. For r>1 and strictly distinct times a sufficiently short pulse hitting only one probe of the chosen color class has positive intensity, so equality with that class's hit probability is impossible.

## Adaptive upper and lower bounds

Before the first positive read, all answers are zero, so the first k−r+1 queries on that branch of a deterministic adaptive design have fixed times. Any successful design must see its first hit among them, since it still needs r−1 hits. This bounds the intensity by F(k−r+1,L). A randomized limit design is a mixture of such trees. To attain the bound with repeats, take the optimum schedule for that many search reads; immediately upon a hit, repeat r−1 times. For a strictly later, distinct-width schedule, compress the search schedule into [0,L−δ], then confirm within the next δ. The loss in intensity tends to zero as δ→0, because the pulse lifetimes have a continuous exponential law. For each fixed δ only finitely many widths are in the adaptive tree, so the fixed-time rare-event convergence applies to every response path. This statement is not an upper bound for arbitrary K-dependent designs with growing k.

For example k=3 and r=2 give a fixed coefficient at most 1 but an adaptive coefficient 2−exp(−L). If the three fixed probes are required to include both endpoints, putting the middle probe exactly at L/2 is the **least** effective choice for two confirmations. Its coefficient is 2exp(−L/2)−exp(−L).

## Archive moves

- [Single-front interval checks](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/research/gilbreath-single-front-interval-budgets-all-fault-levels.md) motivate counting the start of a positive run rather than treating individual reports as independent.
- [Uneven clock quadrature](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/research/project11-cactus-finite-size-quadrature-and-uneven-clock.md) suggests concavity in gaps, valid here for a single hit but not for raw multi-hit spacing.
- [Lonely Runner argmax probe](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/04-computation/lrc14_tourmap_diophantine_probe_kps-S2-wf.py) separates which marks can appear from which an observation menu actually hits. Here the cyclic color class gives the smaller compulsory menu.
- [Sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) motivates pricing only the one-mark intensity; this does not control exceptional starts pointwise or prove #935.

## Higher layers: detecting a cluster of a marked primes

Use the indicator that at least a distinct primes p>k with p² dividing a site are simultaneously active, for fixed a≥2. On the (log K)^a scale the common interval of the decisive cluster is a single pulse of rate a, with total intensity (1+aL)/a!. Its entry measure is (δ₀+a dt)/a!, and the remaining lifetime is independent Exp(a). For fixed times t_i the intensity of joint positivity is exp(−a(t_last−t_first))/a!.

This follows by applying [Littlewood's factorial/CRT truncation](https://github.com/eliottcassidy2000/math/blob/0d741fa753079e3bc7d26aca61ec6fe4a6b09a48/research/littlewood-erdos935-square-loss-rare-event-hierarchy.md) to the fixed window. Trim at p≤K(log K)^(a+2); the expected number of omitted visible primes on that window is O(1/((log K)^(a+2) log K)), negligible even before conditioning. The chance of a+1 retained marks is negligible by the cited factorial bound. In the limiting unordered a-tuple intensity, an initial overlap costs 1/a!, while on positive entry times the last of a labeled arrivals contributes rate one and the others must be active, each with intensity one. Divide the a choices by a!. Memorylessness gives the independent lifetime of the overlap. On finite sets of reads, the same result follows directly by multiplying the single-mark spanning intensity a times and dividing by a!.

Accordingly the higher-layer fixed and adaptive coefficients are F(floor(k/r),aL)/a! and F(k−r+1,aL)/a!, with r still the number of confirmations, not the cluster size. The extension uses actual marked primes and the same range K≤X^(1/(2a+2)−δ) as Littlewood, not an assumed independent prime model.
