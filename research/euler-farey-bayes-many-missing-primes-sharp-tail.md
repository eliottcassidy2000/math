# A whole set of missing large primes has the same sharp cubic coefficient

Extend the [exact finite-prime optimizer](paley-farey-bayes-exact-finite-prime-toggle-optimizer.md). Let S be any finite or infinite set of primes greater than P≥3. In the limiting Farey root observer, if precisely S is missing from the all-common pattern, then uniformly in S,
```
R(all)−R(all minus S)
 = [4/(27 ζ(2))] (sum_{p in S} p^(-3)) (1+O(1/P)).
```
The empty set has zero deficit. In particular there is no cancellation between high-prime losses at leading order, even for very sparse sets of deletions. This conclusion keeps the marginal Euler products intact.

Proof. Insert the missing primes one at a time, or use finite truncation and the cubic continuity bound. At the toggle for p, write U,V for the background products. Every noncommon background prime is >P. Telescoping products of numbers in [0,1] gives
```
E|U−V| ≤ 2 sum_{q>P} q^(-2) = O(1/P),
```
since a disjoint hit contributes at most 1/q with probability 2/q, while common hits contribute no difference. Both marginal means are 1/[ζ(2)(1−p^(-2))].

Set c=1−1/p and S0=(U+V)/2. The rectangle integral in the one-prime formula has integrand UV F_uv(xU,yV) for c≤x,y≤1. Uniformly in these variables,
```
|UV F_uv(xU,yV) − 4 S0/27| ≤ C (|U−V| + S0/p).
```
To check it for p≥7, on |U−V|≤S0/4 the coordinates U,V are each within S0/8 of S0, so yV<2xU uniformly and only the rational mixed-derivative formula applies. Rescale by S0; the integrand is S0 times a smooth rational function on a fixed compact rectangle around the equal-input point, where its value is 4/27 at x=y=1. Bounded first derivatives give the estimate. Outside this region, the rational kernel with its UV factor, as well as 4 S0/27, is bounded by an absolute constant times S0. That is at most a constant times |U−V| there. The finitely many smaller p can be absorbed into the constant. If S0=0 both quantities vanish.

Integrate over the parameter rectangle of area p^(-2), average, then multiply by the CRT factor 1/p. Each toggle is consequently p^(-3) times [4/(27ζ(2))+O(1/P)], with a constant independent of S and the stage of insertion. Sum over S. Absolute convergence of the previous uniform cubic bound justifies the infinite limit.
