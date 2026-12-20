# The CRT roster only needs one annulus above its cutoff

This sharpens the [effective finite optimizer roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md). Use its same Q, Q0, J0, L, and shifted prime coordinate P=p−27. No product of all the shifted prime denominators is needed: every maximizing bank either goes greedy directly after Q or enters greediness via one prime with shifted coordinate in (Q,2Q). For each prefix requiring the extra prime, the search is in a window of size O(t^(-2/3)) in shifted coordinates, where t is its rational affine cap. This does not make the astronomical threshold Q practical, prove uniqueness, or say anything about actual consecutive-prime runs.

## A cube-scale gap between selected weights

Let C=8192. For two successive selected weights x=1/P and y=rx with P>Q, in fact r<C P^(-1/3). Otherwise the same missing-intermediate-prime rule forces the interval with endpoints A=P/(1+r) and B=P/(1+31r/32). Its ordinary width is at least Pr/128 ≥64 P^(2/3). By the roster's two-prime cube bound, two distinct shifted primes lie above A and within 12(A+27)^(2/3) of A, hence inside [A,B]. Their relative distance above A is <10^(-6) at these scales. Use this one pair to force the filled interval [0.501 A,0.507 A]. Unlike the original interval, this already has fixed logarithmic width greater than 0.011.

Now use the roster's identical downward log recursion. After 230 iterations the width is greater than two. The initial extra step decreases the lower endpoint by less than two in log coordinates (A≥P/2); thus at that stage the upper endpoint is at least log P−232. The overlapping intervals from that stage onward, down through first lower endpoint at or below L+1, cover the entire defining reciprocal inventory [1000 J0,Q0]. Indeed Q=2^400 Q0 and 400 log 2>232. This forces reciprocal mass greater than one, an impossibility. The proof uses the original fixed-width propagation only after finding the first two primes, so the initial width is allowed to shrink as P^(-1/3).

## The shortened roster

For any optimizer, keep its finite prefix through Q and let its rational cap be t. Write x for its next selected weight and m for the whole tail mass. The gap above gives m−x ≤ 2C x^(4/3): subsequent ratios are all bounded by C x^(1/3)<1/2. The product bound gives m≤t≤m+45m², by the affine cap comparison and zero final score. Since m≤2x and x<1/Q, these imply

    x ≤ t ≤ x+3C x^(4/3) < 2x.

If t≤1/Q, the original explicit greedy entrance theorem already applies: every weight strictly below the cap is unused and t<1/J0. If t>1/Q, then P<2Q. Discard a prefix in this second case if t≥2/Q. Otherwise the extra prime only needs to be tried in the intersection

    Q<P<2Q,      1/t ≤ P ≤ 1/(t−3C t^(4/3)).

The latter interval has width O(t^(-2/3)) because 3C t^(1/3)<1/2. One may use a rational outward enclosure or compare cubed rational inequalities for exact enumeration. After appending that prime, the original entrance check still applies, as in the effective roster: the remaining mass is at most x/3 and its cap is <x/2. Retain the original positive-score, slope and valid-mass filters; they ensure the roster includes every optimizer and no retained branch exceeds the true supremum. The former product cutoff was a height bound without any knowledge of the prefix residue; this stronger cutoff comes from composing the cube-gap scale with the mass cap of each named prefix.

Three useful dictionary entries: a cube interval gives a local two-mark witness; the expanding log intervals supply a global coverage certificate; the affine cap is a one-number read that can be used only after the marked prefix has been fixed. None substitutes for the others.
