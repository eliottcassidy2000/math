# The twin-prime triangle deficit from averaged or partly missing weighted counts

The [many-flat-window test](https://github.com/eliottcassidy2000/math/blob/7ad653efb49d4f838c57464d592c8d3c3cb82538/research/hardy-littlewood-triangle-deficit-many-log-windows-sharp-exponent.md) needs all its signed bounds near the target. The [compact exponential test](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md) removes the flat-window frequency aliases. Here a single weighted twin sum remains equivalent when its error is only controlled on average, or when an unknown set of samples is missing. The bounds below are sharp among nonnegative nondecreasing counts, even with at most one new count at each integer.

Put (V(X)=2C_2\int_2^X du/\log^2u), (A(X)=\#\{p\le X:p,p+2\text{ prime}\}), and
```
B(X)  = ∑_{p,p+2 prime} (X−p)_+ = ∫_2^X A(u) du
B₀(X) = ∫_2^X V(u) du
E(t)  = B(exp t)/B₀(exp t)−1.
```
If o(1) relative error for this weighted sum holds in local log L^p on every [t−1,t+1], for any one fixed p≥1, then A(X)/V(X)→1. The reverse holds as well, so this is equivalent to the pinned [triangle-deficit target](https://github.com/eliottcassidy2000/math/blob/ae43bc09941bdcb596ab648163116eb65a832b4e/research/hardy-littlewood-triangle-deficit-isolated-gap-and-two-log-scales.md). In particular an averaged estimate can suffice; no pointwise estimate of the smoothed sum needs to be assumed.

## Quantitative estimates

If |E|≤ε outside a measurable bad set of length at most η in [t−1,t+1], then, for t large and ε,η small,
```
|A(exp t)/V(exp t)−1| ≪ η+√ε.
```
The unmarked normalized triangle deficit is therefore O(η²+ε+V(exp t)^−2), with the same reference rounding as in the pinned reduction. If ε_p denotes the L^p norm of E on that interval, the count error is O(ε_p^(p/(2p+1))); the normalized deficit is O(ε_p^(2p/(2p+1))+V(exp t)^−2). The mean-square case thus gives the count exponent 2/5 from one averaged weighted sum, not three uniformly controlled flat windows.

For discrete samples take a log grid of mesh h and let up to k samples in the neighborhood be missing or unreliable. If all other samples obey the bound ε, the same count error is O((k+1)h+√ε). As an exact asymptotic criterion on a prescribed increasing unbounded sequence of log sample points: successive gaps tending to zero are sufficient; if they do not, no theorem based solely on monotonicity and sparse reads can force A/V→1.

## Proof

Let X=e^t and let 0<δ≤1/2. Choose two good points u<v on the forward side, one in [t,t+δ/4] and the second in [t+3δ/4,t+δ]. They exist if δ/4>η. For the grid, require δ/4>(k+1)h. Choose a backward pair by reflection. If a=e^u and b=e^v, then b−a is comparable to Xδ. The endpoint estimates and B₀(e^s) comparable to XV(X) imply
```
(B(b)−B(a))/(b−a)
  = (B₀(b)−B₀(a))/(b−a) + O(ε V(X)/δ)
  = V(X)(1+O(δ+ε/δ)).
```
Here the last step uses bounded logarithmic derivative of V(e^t). On the forward pair the left side is at least A(X), and on the backward pair it is at most A(X), regardless of any errors between the endpoints. Take δ comparable to η+√ε (or the grid expression); zero error follows by a limit. For finite p, Chebyshev with threshold q gives η≤(ε_p/q)^p. Choose q=ε_p^(2p/(2p+1)). The easy converse follows by integrating A=(1+o(1))V and absorbing the finite initial segment. On a sequence of mesh tending to zero the same endpoints can be selected with δ tending to zero and δ larger than both the local mesh and the square root of the observed error.

## Sharpness and invisible gaps

Choose a smooth bump ψ supported in (−1,1) with ψ'(0)≠0. For a width δ centered at a large t₀ perturb B₀(e^t) by
```
c δ² B₀(exp t₀) ψ((t−t₀)/δ).
```
Its derivative in X gives the perturbed A. At t₀, the relative change in A is comparable to cδ, since B₀(X)/(XV(X))→1/2. The additional derivative of A with respect to X is O(c V(X)/X) throughout the bump, so choosing a fixed small c preserves 0<A'<1 for all sufficiently large centers. The relative change in B has size O(δ²) and vanishes outside a log interval of length 2δ. Its L^p norm is O(δ^(2+1/p)). This proves sharpness of the powers and of the bad-length term: one can place the bump entirely between the trusted samples. If the log design has infinitely many gaps of nonvanishing length, put fixed-width disjoint bumps inside a subsequence of those gaps. Then observed errors are zero in the smooth model but the relative count errors remain nonzero at the centers.

To get a genuine counting function with at most one new count per integer, floor the increasing A at integers and extend by steps. The induced change in A is O(1) and in B is O(X), negligible relative to V and B₀ at arbitrarily late centers. Thus the tiny sampled errors after rounding still tend to zero while the fixed-width aliases persist. The construction is not about actual twins.

The unresolved arithmetic input is the local L^p estimate for the displayed weighted twin sum. The reduction does not assume or prove such cancellation.
