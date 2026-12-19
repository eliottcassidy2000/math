# The half-loglog critical gauge is zero

Fix either bias sign 0<|rho|<1. The [canonical prefix quotient and half-power bounds](https://github.com/eliottcassidy2000/math/blob/507d414b5c4a61b2f948fbd3a0fe1f536576ee26/research/gilbreath-phase-collision-critical-gauge-zero.md) reduce collision roots to fair pairs of bit blocks, forbidden to take one particular holding step at rank difference zero. A nonuniform cover improves its endpoint: the collision set has zero measure also for
```
g(t) = (log(1/t))^(-2) (log log(1/t))^(1/2).
```
Combined with the linked lower bound, this gives zero for beta≤1/2 and infinite locally just above the first collision for beta>1/2.

## Survival from arbitrary states

In block time the difference D has increment distribution (1,4,6,4,1)/16 at −2,…,2. At zero one labeled holding move is killed with probability q=1/16. Let S_x(z)=sum P_x(survive n) z^n and U_x(z)=sum P_x(D_n=0) z^n for the unrestricted walk. First killing decomposition gives
```
S_x(z)=[1+q z(U_0(z)−U_x(z))]/[(1−z)(1+q z U_0(z))].
```
Here U_0(z) is bounded above and below by constants times (1-z)^(-1/2) near 1, as in the linked proof. Fourier expansion uses step characteristic function cos^4(theta/2) and gives U_0−U_x bounded above by a constant times the integral of (1−cos(x theta))/theta² on [−pi,pi], hence by C|x|, uniformly near z=1. By monotonicity of survival and substituting z=1−1/n, P_x(survive n)≤C(1+|x|)/sqrt(n).

The killed chain has a positive harmonic function comparable to 1+|x|:
```
h(x)=|x|+16+(1−u^|x|)/(2 sqrt(2)),   u=−3+2 sqrt(2).
```
For |x|≥2 this follows from the increment polynomial; checking x=0,±1 includes the killed holding step. At block n the h-transformed mass of an individual surviving labeled prefix is 16^(-n) h(D_n)/h(0). This defines a probability law on the surviving paths.

## Adaptive stopping covers

Fix an interior compact parameter interval. Each relevant prefix of n blocks supplies O(1) sublevel intervals of size at most exp(−c 4^n), by the earlier uniform analytic argument; the total gauge cost per prefix is O(16^(-n) sqrt(n)). The bound applies to canonical prefixes with the first phase disagreement in the fixed bounded set required on this compact.

Under the h-law, from any current state, the probability after N steps of h(D_N)≤epsilon sqrt(N) is at most C epsilon: multiply the unrestricted killed survival bound by epsilon sqrt(N)/h(start). Thus with uniformly positive probability the state at time N has absolute value ≥c sqrt(N), for a fixed c>0 and all large N. Starting there, in the next N steps the unrestricted walk has probability at least c_K>0 of staying within the half-line of that state and ending at absolute value ≥K sqrt(2N), uniformly in the starting state. Indeed, by the functional central limit theorem, increments along that sign stay above −c sqrt(N)/2 and end above K sqrt(2N) with probability bounded below. On those paths there is no killing, and the terminal-to-start harmonic weight is bounded below by a positive constant, since their displacement is positive along that sign. So under the h-law there is a uniformly positive chance to reach the K sqrt(time) barrier at the end of each doubling block (split the block into two comparable subintervals). The Markov property implies an almost surely finite first hit after any fixed starting time.

Stop each path at its first such hit or truncate at depth 2N. All hit prefixes form a disjoint cylinder family. Their total root-cover cost is O(1/K), since their gauge cost is at most O(1/K) times their h-mass. The cost of unhit surviving prefixes at time 2N is at most O(P^h(no hit through N)): sum over the no-hit prefixes at N and apply the arbitrary-state survival bound for the remaining N steps, using h(x) comparable to 1+|x|. This term tends to zero. Every collision gets covered by one of these prefixes, including any exceptional infinite path that never hits. Force all stopping depths beyond any desired minimum, then let K grow. The resulting Hausdorff gauge measure vanishes. Exhaust the full parameter interval by compact subintervals.

This is a result for the synthetic phase mean, not a distribution theorem for prime gaps. The adaptive cover avoids a fixed-scale loss by pricing a prefix at the first unusually large marked rank difference, rather than pricing all equally deep prefixes.
