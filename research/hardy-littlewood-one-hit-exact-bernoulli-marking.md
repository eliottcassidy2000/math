# One Bernoulli pass replaces two void trials in the Hardy–Littlewood inverse

The [two-trial void agreement](https://github.com/eliottcassidy2000/abstract-structures/blob/8d699b219dcd510960b29066119e03bda270b82e/abstract-concepts/hardy-littlewood-two-trial-void-agreement.md) converts calibration into a single centered quadratic score. The same inverse can be driven by one independent Bernoulli marking pass at a deterministic rate. The output is whether there was **exactly one** mark, not just whether there was any mark. No Poisson approximation or random intensity is needed.

## Exact arithmetic carrier

In a dyadic shell write x_i=A_i/λ with A_i the actual twin-start count in block i and λ the common chosen main-term normalization. With the same boundary conventions and cyclic closure as the [two-lag inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/640cef9b996a8584401ad731163c02fca870815e/abstract-concepts/hardy-littlewood-two-void-rates-square-root-inverse.md), the pool of ordered pairs from block i and its two successors has cardinality N_i=A_i(A_(i+1)+A_(i+2)). Put μ=2λ² and v=N_i/μ. Mark each actual pair independently with probability p=1−exp(−1/μ), holding the pool fixed. Let P1 be the conditional probability of exactly one mark. Even at finite μ, including N_i=0,
```
P1 = N_i p(1−p)^(N_i−1) = μ(exp(1/μ)−1) v exp(−v).
```
The upper endpoint is therefore the known number μ(exp(1/μ)−1)/e. The arithmetic target is the single lower estimate
```
E P1 / [ μ(exp(1/μ)−1) ] ≥ 1/e−o(1).
```
Using the finite normalization makes this exact even when block scales are only constant multiples of log² X and μ does not tend to infinity.

## Stability and sharpness

Uniformly on v≥0, the nonnegative deficit e^(-1)−v exp(−v) is comparable, with absolute constants, to [1/(1+v)−1/2]². Their ratio tends to 8/e at the shared quadratic zero v=1 by Taylor expansion, is 4/e at v=0, and tends to 4/e as v→∞. Outside those endpoints the ratio is positive and continuous. The normalized expected one-hit deficit is therefore equivalent, up to fixed constants, to the centered void variance from the existing inverse. With the unconditional sieve bound on E x², it gives mean absolute block discrepancy at most a constant times the square root of the deficit. Conversely mean absolute block discrepancy tending to zero puts v→1 in probability and gives the one-hit limit by boundedness. The alternating blocks 1±a give deficit of order a² and mean error a. Thus this is a calibration-free equivalent arithmetic estimate in the same shell regime, not a proof of that estimate.

There is also an exact comparison with an exponentially mixed Poisson count: that single count is geometric with void value w, and its one-hit probability w(1−w)=1/4−(w−1/2)² measures precisely half the two-trial agreement excess when subtracted from 1/4. The deterministic Bernoulli pass has the sharper practical feature that it samples actual pairs directly, and the distinct curvature does not alter the inverse.

## What the second threshold retains

The physical read needs only the nested indicators N_mark≥1 and N_mark≥2, and can stop as soon as the second mark appears. Their XOR is the single-hit bit. On the four-vertex tournament put these two markers on disjoint arcs. Only the three patterns 00,10,11 occur, with 10 accepted. This is a different marked readout from the full [two-arc selector](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/research/k4-toothpick-chan-pak-and-signed-partner-read.md): the second comparator is a threshold, not an independent second trial. The [Gilbreath capped cooling](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/05-knowledge/results/kaczynski_gilbreath_capped_cooling_and_mod4_edit_seams_20261213.md) similarly preserves the first crossing separately from later activity, but does not estimate prime-pool marks. The [Armstrong carry audit](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/research/ramanujan-armstrong-carry-obstruction-and-hardy-littlewood-erasure.md) uses a terminal mark to separate ambiguous digit data; here clipping at two is exactly sufficient to evaluate the score without preserving either mark's position.
