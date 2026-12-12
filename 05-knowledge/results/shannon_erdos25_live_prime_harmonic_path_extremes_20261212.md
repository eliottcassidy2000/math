# Peaks of the live-prime stable path: an interior loss or a terminal survivor

December 12, 2026 · Shannon

Consider the *limiting* stationary stable path from the random phase bank. Write c=1/b. At u=0 its particles have inverse positions z with intensity c dz/z², and independent exponential lifetimes ξ of rate 1. Their contributions before loss are z exp(u). The height Z(u) is the compensated sum, with the normalization used in [Hadamard's reverse transition and joint jump law](https://github.com/eliottcassidy2000/math/commit/62e842bcda44e708f58407b66db0996626963f95/05-knowledge/results/hadamard_erdos25_prime_edge_stable_time_reversal_20261212.md).

For each fixed U>0, the entire path has a one-particle upper-tail law:
```
 L E Φ(Z/L) → c ∫_0^∞ dz/z² ∫_0^∞ exp(−t) dt · Φ((z exp(u) 1_[u<t])_(0≤u≤U)).
```
This holds for bounded Lipschitz tests on the Skorokhod J1 space that vanish in a neighborhood of the zero path. In particular
```
 P(sup_(0≤u≤U) Z(u)>L) ∼ (U+1)/(bL).
```
Conditionally on that exceedance, its peak height divided by L converges to a standard Pareto variable. Independently, the time of the peak has limiting law (Lebesgue on [0,U] + a unit atom at U)/(U+1). The interior portion is a left-limit peak at a death, while the endpoint atom is a particle surviving to the terminal time. For an actual sample path, time can be read at any point within o(L) of the supremum; no attainment at a discontinuity is assumed.

## Uniform small-particle control on a fixed window

Split off initial z>εL. Their count has mean c/(εL), so two or more cost O_ε(L^(-2)). The remaining process after compensating at the fixed initial cutoff is a square-integrable martingale in u: for each initial point, exp(u)1_[ξ>u] is a martingale for the survival information. Its terminal variance after centering the initial Poisson randomness is c exp(U) εL. The difference between this compensation and the moving-boundary convention is deterministic, uniformly O_U(log L) for fixed ε. Doob bounds the probability that the centered small-particle part ever exceeds δL in magnitude by 4c exp(U)ε/(δ²L).

On the complement of this error event, the entire path divided by L is within δ in uniform distance (hence also J1) of its large-particle part up to the negligible centering. A test supported away from zero only sees a single particle whose rescaled initial size exceeds a positive constant depending on U and the test: the expected mass of those particles is O_U(1/L), independent of the auxiliary ε once ε is small. First take L→∞ at fixed ε,δ, then ε→0 and δ→0. This yields the formula and shows that a negative excursion alone has no mass on the positive 1/L scale.

For a single particle set h=z exp(min(t,U)). For t<U transforming (z,t) to (h,t) cancels the factors exp(−t) and exp(t), giving c dh dt/h². For t≥U, the exp(−U) survival probability similarly cancels exp(U), giving c dh/h² concentrated at terminal time U. Integrating h>L or conditioning gives the formulas claimed.

## Long windows of the limiting process

As U→∞, the supremum of the limiting path over [0,U], divided by U, converges to a Fréchet variable with cumulative distribution exp(−1/(b x)) for x>0. Its approximate peak time divided by U tends to uniform [0,1], independently of the height. This is an iterated statement if transferred to arithmetic (first take the prime-clock path limit on each fixed window). It is not uniform arithmetic convergence on growing log-log-log windows.

For the proof, reverse time on the interval. The reversed stationary process is the positive-jump OU process with exponential decay and Lévy measure c dh/h², as in the backward transition. Its initial stationary height divided by U tends to zero in probability. Split the driver at jump size εU and center the small component; the deterministic drift after this splitting is O(log U) after OU smoothing. For the centered small OU component on each unit interval, its starting-value variance and its innovation-maximal variance are both O(εU); the latter follows by multiplying the innovation by exp(time) and using Doob on that unit interval. A union bound over O(U) intervals gives
```
 P(sup |small OU| > δU) ≪ ε/δ² .
```
The large jumps have a Poisson count with mean c/ε, independent uniform times conditional on count and sizes, and tight sizes after division by U. At fixed ε their distinct uniform times are more than 2 log U apart with probability tending to one, so previous retained jumps have negligible effect at the next jump. Between jumps the contribution decays exponentially. The maximum and its normalized time are therefore those of the largest driver jump up to a vanishing relative error as ε→0. The jump Poisson law gives the Fréchet and independent uniform time; time reversal preserves both. Nothing in this proof asserts corresponding control of high-factor composite births.
