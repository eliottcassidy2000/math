# Exact entropy of narrow Collatz boundary strips

Let α=log₃2, β=1−α, and D_t=S_t−αt where S_t counts odd bits among the first t parities. In Littlewood's [marked height boundary](https://github.com/eliottcassidy2000/math/commit/828f389a9e72d5714ecb0cdd0524606d6ab0e654), the entire no-contracting-prefix boundary has dyadic dimension H₂(α). Here restrict it to 0≤D_t≤W at every t. The [September strip census](https://github.com/eliottcassidy2000/math/commit/a810b9bb4bd2cde7d4dbdac5d82619a6122337aa) gave finite-depth numerical entropy estimates in log-base-2 height units. The [ambient-topology atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/fb96d73834f6beb700276684fd7d8cbd813ec9e8) distinguishes the symbolic carrier from genuine integer heights.

## Exact rotation calculation for every W<2

If W<1 there is no infinite tape: the fractional part of D_t is fixed, and irrational rotation eventually visits outside the interval. At W=1 exactly one infinite tape survives, S_t=ceil(αt). Write W=1+δ for 0≤δ<1. For t>0, set r_t=ceil(αt)−αt. This rotates by β modulo 1. The lower choice S_t=ceil(αt) is always allowed; the upper choice (one additional odd bit cumulatively) is allowed exactly at visit times r_t≤δ. Let b_t∈{0,1} denote the choice.

Off the visit set b_t=0. Consecutive visit times form runs. Within a run, b_next≤b on a no-wrap rotation step (base count increases by one), and b_next≥b on a wrap step (base count does not increase). Entering a run must wrap, so the lower choice just outside imposes no extra restriction. Exiting must not wrap, also imposing no restriction. At time zero fix S_0=0, which only affects the first partial run.

For a run of length ℓ, its number of choices is A=u+v: start at (u,v)=(1,1), replace (u,v) by (u+v,v) on a no-wrap step or (u,u+v) on a wrap step. Run lengths are uniformly bounded for any fixed δ<1. Indeed, the complement contains an open interval; finitely many of its rotated preimages cover the circle by compactness and minimality of irrational rotation. Classify entry phases in [0,δ] with predecessor outside, splitting into intervals wherever a future r hits 0 or δ within that bound. The exact entropy is the sum over entry intervals I of |I| log₂ A(I). Endpoint coincidences do not affect limiting frequencies.

Proof of dimension: each whole run selects one allowed block independently; any finite word cuts at most one incomplete final run. Equidistribution gives the entropy as the limiting logarithmic prefix count divided by depth. For the lower bound choose uniformly and independently in each run; cylinder masses differ from the reciprocal prefix-product by a bounded factor because run lengths are uniformly bounded. The mass bound gives the matching lower Hausdorff dimension for binary cylinders of diameter 2^(-depth).

## Closed forms and the historical overlap

For 0≤δ≤β all visit runs are singletons up to endpoint coincidences, so the dimension is δ. For β≤δ≤α there are only singletons and two-visit runs. Their frequencies are 2β−δ and δ−β, respectively, so the dimension is (2β−δ)+(δ−β)log₂3. This replaces the old 2-height-bit finite estimate: height bits equal W log₂3, and at two bits the dimension is exactly 2α−1=0.2618595071….

At three height bits, δ=3α−1. The entry interval is (2α−1,β), split at 10α−6 (ignore endpoints). In the lower interval the nine internal relations are DUDDUDDUD, where D=no-wrap and U=wrap, yielding 112 choices. In the upper interval the six internal relations are DUDDUD, yielding 30 choices. Thus the exact dimension is
```
(8α−5) log₂ 112 + (7−11α) log₂ 30 = 0.616225649366…
```
To replay the split, for an entry phase r step r←r+β mod 1 up through the first exit r>3α−1. The only internal boundary of those entry phases, from 0 or 3α−1 encountered before exit, is 10α−6 (substitute the endpoints in r+jβ, j=0,…,10). This gives the exact counterpart to the archived 0.6165 finite estimate.

## No positive integer inhabits a bounded nonnegative strip

This holds for every finite W, not just W<2. If a positive starting integer n had such a full parity tape, affine expansion gives
```
T^t(n) = p_t (n + Σ_(i<t, bit_i=1) 1/(3 p_i)),    p_t=3^D_t.
```
Since 1≤p_i≤3^W, the orbit is bounded below by n+S_t/3^(W+1) and above by 3^W(n+t/3). It tends to infinity, hence has no repeated vertex. Consequently its vertices have positive lower density in the natural numbers: the first floor(X/(2·3^W)) vertices are distinct and below X for all sufficiently large X.

But from any orbit vertex the next k bits have between αk−W and αk+W ones, because D changes by at most W. The length-k parity cylinder is one residue mod 2^k. The density of the union of these balanced cylinders is at most
```
2^(-k) Σ_(|j−αk|≤W) binom(k,j).
```
It tends to zero (α>1/2, by the elementary binomial tail bound or Stirling). The full orbit belongs to this union at every k, contradicting positive lower density. Thus every positive integer whose parity never has a contracting prefix must have unbounded drift. This does **not** show that such a positive integer cannot exist: it excludes only bounded-width symbolic survival. In particular it provides a direct proof of the bounded-strip exclusion identified in the [older thin-orbit program](https://github.com/eliottcassidy2000/math/commit/a849352e9de7330db0e0a7a224ff40b137e1c9f4), without needing its bootstrap bound.
