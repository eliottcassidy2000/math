# Rule 30 extreme lifetimes: an all-separation overlap bound with rate

**Proved.** On a fair IID initial row, write E_x(k) for a flip at x still changing its outermost left-moving descendant after k steps, and let W count E_x(k) in N consecutive sites. Uniformly for k→∞ and N 2^(-k) in a compact positive interval, the total variation distance between W and Poisson(N 2^(-k)) is O(1/k). The same estimate holds for a finite marked histogram (fixed spatial intervals and fixed excess-lifetime bins), using its exact finite-N intensities. Thus the edge lifetime process has a spatial Poisson limit with independent geometric excess marks, despite exact enhancements at fixed nearby separations.

This quantifies [Euler's qualitative all-separation Poisson argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796963367393399) and uses the [fair strip recurrence](kaczynski_rule30_edge_lifetimes_separation_six_eight_plastic_20261211.md). No fixed-seed or prime-randomness claim is made.

## Keep the d spare labels AND use the strip kill event

At odd separation the two k-step events are independent by leftmost-characteristic triangularity. For positive even separation 2d, put p=2^(-k). For d≤k the right strip's first d zero-gates have labels distinct from all k left zero-gates. Thus their joint cost is exactly p 2^(-d). Given these gates, the initial strip can have a conditioned distribution, but the independent fresh injection for subsequent evolution is untouched: given the left gates, the m=2d initial strip bits and the fresh bits are mutually independent, and no fresh injection can reach column 2d during its first d reads. This follows from speed at most two in the shifted frame (first fresh value enters column 1 at time 1).

Consequently one can multiply the spare-label cost by a uniform strip survival estimate, rather than taking the minimum of the two upper bounds. There are absolute c,C>0 such that for d≤k/8,
    
    P(E_0(k) ∩ E_2d(k)) ≤ C p 2^(-d) exp(-c k / 2^d).      (1)

Here is that uniform estimate. Restart from any initial strip state. Under the left zero gate column 1, a(t), is a fair fresh bit at each new time, and column 2 updates by a(t) OR its old value. With probability at least 1-exp(-c k) it is permanently one by time floor(k/4); the event of failing to latch by then depends only on fresh inputs up to that time. For d=1, right survival itself forbids latching, giving the bound directly. For d≥2, the column 2d−1, shifted back by d−1 time steps, is an adapted invertible triangular transform of the fresh a-stream: a reaches that site first by d−1 successive two-site XOR hops, and the unique fastest path contributes a with coefficient one. Thus the remaining output stream, starting at time floor(k/4)+d (or later), is IID fair conditional on the latching history. This is a statement in the *unconditioned* future strip evolution; do not condition the stream on right survival.

A run of d−1 consecutive zeroes in column 2d−1 while column 2d stays zero is impossible once column 2 is latched. Indeed, if adjacent columns i−1,i are zero for L times and i is additionally zero at the immediately following time, the update of i implies column i−2 is zero for those L times; updating i−1 gives column i−3 zero for the first L−1 times. Repeat, retaining one extra final zero of the even column at each stage, to get column 2 zero. Reserve one trailing time read for this argument. There are then at least k/2 usable output bits for all sufficiently large k with d≤k/8.

An IID fair bit stream has probability at most C exp(−c k/2^d) of avoiding a run of d−1 zeroes for that many reads. To see the scale, search for the length-d word 1 followed by d−1 zeroes in each separate block of length 2^d+d−1. The count has mean one. Overlapping occurrences are mutually exclusive (this word is unbordered) and disjoint ones independent, so its second moment is at most two. Each block succeeds with probability at least 1/2. Combining this with the latching probability proves (1) from every initial state, and hence also under the initial d-gate conditioning.

For k/8<d≤k retain just p 2^(-d). With u_d=k/2^d, the sum of u_d exp(−c u_d) over a dyadic grid is uniformly bounded (geometric near zero and exponentially small at infinity). Thus

    ∑_(1≤d≤k) P(E_0(k) ∩ E_2d(k)) = O(p/k).

The odd separations through 2k contribute O(kp²). At larger separations the initial dependence intervals are disjoint.

## Elementary total variation and marked version

Take blocks of length floor(√N) with gaps of at least 2(k+J) sites, where J is the highest finite tested excess (J=0 for the unmarked count). Drop leftover sites at the end and, for a fixed spatial histogram, blocks straddling its boundaries. Their expected event mass is O((k+J)/√N) in the regime Np≈1. The remaining blocks are independent. Within one block of length B, the expected number of unordered pairs of hits is O(Bp/k+Bk p²+B²p²). Over all blocks this is O(1/k), so we can discard multiple-hit blocks at that total probability cost. The change in intensity is also O(1/k), since a block with j≥2 hits loses at most j≤2 binom(j,2) hits.

Each retained block now contributes no mark or one mark, with total hit probability q≤Bp. A vector of independent Poisson counts with the same categorical rates is within O(q²) in total variation: the sum is Poisson(q), differs from Bernoulli(q) by O(q²), and one mark is assigned with the same conditional distribution. Sum those costs over blocks and restore the exact intensities at an O(1/k) cost (couple Poisson coordinates by adding independent increments). Mark bins are defined by the exact one-point tail P(lifetime≥k+j)=p2^(-j), so the limiting excess mark has P(excess≥j)=2^(-j), j≥0. Use fixed disjoint spatial intervals and finite categories including a final tail bin; this identifies the spatial marked point process. In particular P(max<k)=exp(−Np)+O(1/k).

## Three archive draws

* [Prime-pair midpoint lens](../../07-reflections/pair-lens-twin-primes-s495.md): separate midpoint and half-gap; here stationarity removes the midpoint and the half-gap d governs the unused-label penalty.
* [Simple-pivot strict transform](../../01-canon/theorems/THM-3231-fraction-free-simple-pivot-wall-second-order-blowup-carry.md): retain the exact term invisible after projection; here keep the d spare labels as a separate multiplicative factor, not a competing estimate.
* [Lonely runner third-tooth prefix envelope](../../07-reflections/lrc14-third-tooth-competition-third_tooth_20260902.md): distinguish candidate pairs from actual frontier constraints; here a fastest path identifies the live fresh coordinate, and one output run kills the whole overlap.
