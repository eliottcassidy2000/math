# The marked-spine residual has an exact first-passage clock

This follows the [physical-time Poissonized Ewens coupling](https://github.com/eliottcassidy2000/math/blob/5a5e1700239c73fb2868e189a32d12876c2e00e0/research/project03-marked-spine-poisson-ewens-count-residual-coupling.md) and contrasts with the [fixed-depth Gamma read](https://github.com/eliottcassidy2000/abstract-structures/blob/baa63557054f124b19a30b817120a9f0b4f97622/research/project03-marked-spine-log-poisson-clock-and-late-mass.md). Use the marked PD(0,θ) limit with attachment rates P_i (in the spine, multiply the physical depth by 2π² to use this clock). Let M(u) be the unread normalized mass and define T_ε as the first clock time with M(u)<=ε, for 0<ε<1. Let K_ε be the number of newly discovered pieces at that time.

**Exact joint law.** For q>=0 and 0<=z<=1,
```
E[z^K_ε exp(−q ε T_ε)]
 = z ε^[θ(1−z)] (1+q ε)^[θz−1] / (1+q)^[θz].
```
Independently of both T_ε and K_ε, the fraction M(T_ε)/ε is Beta(θ,1). In particular at θ=2 the required scaled observation radius ε T_ε is a mixture of Exp(1) with weight ε and Gamma(2,1) with weight 1−ε. Its mean is 2−ε, variance 2−ε², and K_ε−1 has exactly a Poisson mean 2 log(1/ε). The Gamma(2,1) approximation for the required radius has total variation distance ε/e: the densities of the two mixture components cross at 1, and the excess mass below 1 for Exp(1) over Gamma(2,1) is ∫_0^1 (1−x)e^(−x)dx=1/e.

## Proof: use log unread mass, not log arrival depth

In discovery order the size-biased residual multipliers B_i are iid Beta(θ,1). Conditional on the ranked masses, independent first-arrival clocks give a waiting time of rate equal to the unread mass, independent of which available piece wins. This makes the interarrival times E_i/R_(i−1), where the E_i are independent Exp(1), independent also of all B_i, and R_(i−1) is the product of the preceding multipliers.

The log locations L_j=−log R_j, j>=1, are a rate-θ homogeneous Poisson process, because −log B_j is Exp(θ). Set L=log(1/ε). The crossing step is exactly the initial step plus one step for each location L_j<L. The duration T_ε sums the initial E_1 and the contribution e^s E for each point s<L. Its size-biased appearance order has thus become a renewal clock in a different coordinate from Shannon's unnormalized attachment clock. The next Poisson point after L has independent exponential excess of rate θ, proving the Beta residual ratio statement.

The initial contribution to the joint transform is z/(1+q ε). The independently marked Poisson points supply
```
exp{ θ ∫_0^L [z/(1+q ε e^s)−1] ds }.
```
Evaluating the elementary integral yields the formula. At θ=2,z=1, the transform (1+q ε)/(1+q)² decomposes with the claimed mixture weights. Thus a fixed-depth read and a depth chosen to achieve a guaranteed mass tolerance have different exact finite laws even though they share a limiting Gamma family. This does not claim an analogous mass-feedback law for the finite-depth read bank or the arithmetic source.
