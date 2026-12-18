# Unequal low-tail thresholds reveal a shared shock for the span-65 pair

[Littlewood's equal-threshold estimate](https://github.com/eliottcassidy2000/math/blob/6689ad9bb0f79f90b3c00d8b896ced4cdf421f24/research/littlewood-gilbreath-span65-low-weight-tail-dependence.md) gives exponent 71 when both orders approach their compatible floors together. Taking unequal thresholds identifies the entire conditional limit, not just its diagonal.

Keep the same two half-offset sets A,B and pin a compatible spacing address through any fixed Y≥131. Let Z₊ and Z₋ be the nonnegative logarithms of the two singular-series weights relative to their respective pinned floors, and set U±=log(1/Z±) with the convention U=+∞ when Z=0. Take spacing density within the pinned address; write upper and lower densities if a specific threshold's density is not known to exist. As min(u,v) tends to infinity, **uniformly with no bound on u/v**,
```
P(U₊ ≥ u and U₋ ≥ v)
   ∼ K_Y(71) / [min(u,v)^21 max(u,v)^50].
```
The constant K_Y(71) is the same as in the equal-threshold theorem.

## Two different cutoffs

For p>Y there are 50 collision addresses per order, 29 shared, 71 in their union; reduction modulo p does not identify distinct addresses. A single hit has log contribution at least log(1+1/(p−16)), and all contributions are nonnegative. For a threshold e^(−u), a hit below e^u/2 is therefore forbidden for large u. This gives an upper density by CRT.

For the lower bound put R=e^min(u,v) and S=e^max(u,v). Avoid the union of 71 addresses through R, then avoid only the stricter order's 50 addresses from R to S. The exact density is
```
A₇₁(R) · A₅₀(S)/A₅₀(R),
where A_m(T)=∏_(Y<p≤T)(1−m/p).
```
For the looser order, in the intermediate band the allowed residues are uniform on the complement of the stricter order's set. A remaining hit therefore has probability O(1/(p−50))=O(1/p), and contributes O(1/p). Beyond S use the same bound without any restriction. For the stricter order, only primes beyond its own cutoff contribute. Thus the conditional expected log remainder for either order is O(1/(T log T)) at its own cutoff T. Markov removes a relative O(1/log R) of the CRT avoidance set to satisfy both thresholds.

The density statement about the intermediate band uses finite CRT only. For the infinite remainder, average first over spacings up to X for each fixed R,S. With the finite period Q fixed, each remaining hit has frequency O(1/p+Q/X); only p≤X+65 can hit when d>65. Its O(1/p) log term leaves an O((Q/X) log log X) error, which vanishes. This is the same order of limits as in the equal-threshold proof. Mertens' product gives the displayed asymptotic from the lower bound. The upper bound is identical with both cutoffs halved, which changes neither asymptotic logarithm. All relative errors can be taken in terms of the smaller cutoff.

## Conditional common-shock limit

Condition on U₊,U₋≥x and set W±=log(U±/x). For a,b≥0 the limiting survival function is
```
exp(−21a−21b−29 max(a,b)).
```
This is the law of (min(E₊,E₀), min(E₋,E₀)), where E₊,E₋,E₀ are independent exponentials of respective rates 21,21,29, a [Marshall–Olkin common-shock law](https://doi.org/10.1080/01621459.1967.10482885). The density above confirms convergence of this conditional distribution by inclusion-exclusion on upper rectangles; the two marginal limits are continuous. In particular, **29/71 of the limiting law lies on the diagonal**, since the common clock wins the exponential race with that probability. This is diagonal mass of the rescaled limiting law, not a claim that the original two real weights are exactly equal with positive density.

The pair thus exhibits negative overall covariance yet a shared rare-event component after conditioning near compatible floors. This says nothing about observed consecutive-prime runs or the leading Gilbreath column.

```js
const A=[0,2,15,18,29,32,54,65], B=[0,2,14,20,27,33,54,65];
const L=new Set(A.flatMap(a=>B.map(b=>a-b))), R=new Set([...L].map(a=>-a));
const shared=[...L].filter(a=>R.has(a)).length;
if(L.size!==50||R.size!==50||shared!==29||new Set([...L,...R]).size!==71)throw Error("address partition");
for(const a of [0,1,4])for(const b of [0,1,3])
 if(Math.abs((21*a+21*b+29*Math.max(a,b))-(21*Math.min(a,b)+50*Math.max(a,b)))>1e-10)throw Error("survival");
```
