# Near-cap stability: a position-specific Pascal bound without a path census

The [global sharp Sperner bound](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md) also follows directly from the positive inverse-transfer formulas. In fact fix one shore of any larger-parent path. Suppose that shore has b stay steps; number its base sites outward from the marked endpoint, starting at index k=0 for the **first site off the path**. Its distance from {0,M} is at most
```
δ · binom(b+k, floor((b+k)/2)).
```
Thus a site well inside a long shore has a smaller bound than its far endpoint. At the far endpoint b+k=n−1, and the [one-coefficient Newton chart](https://github.com/eliottcassidy2000/math/blob/8bb218b3c4b21f9297601d13d68c4ef773ff0ff5/research/shannon-gilbreath-near-cap-binomial-instability.md) attains the global value. These are synthetic real cones.

## Account for one unit of the shared loss

Trace backward from an apex M−δ with δ<M/2. At each transition the larger parent's deficit decreases by exactly the sibling value. The total sibling budget plus the final marked deficit is δ. On the chosen shore use the [positive inverse majorant](https://github.com/eliottcassidy2000/math/blob/ecc9d1c927733736982d2193275580dcc8f1be91/research/shannon-gilbreath-near-cap-sharp-binomial-order-all-paths.md). At a stay it injects the current high parent's deficit; at a growth it injects the newly exposed sibling. An injection with g future growths and s future stays has coefficient
```
C(g,s)=binom(k+s,k−g)
```
at site k, with out-of-range coefficients zero. A stay before the shore first becomes nonempty has no effect. Truncation to the physical shore does not increase the propagation coefficients. Since the upper bound is linear in the nonnegative budget components, it suffices to consider a single unit. If this unit remains at the path endpoint, only stays inject. If it is spent on a sibling on the other shore, the chosen shore receives just an initial segment of those stay injections, so its bound is no larger. If it is spent on a growth of the chosen shore, there is one growth injection, and the only charged stays are earlier than that growth.

## Compress the stay injections to one group

The remaining number g of growths at consecutive stays is nonincreasing in chronological order; s decreases by one per stay. At fixed s the ratio C(g_hi,s)/C(g_lo,s), for g_hi>g_lo and both in range, is nonincreasing in s, since the numerator has the smaller lower binomial index. Thus for two adjacent constant-g groups, compare their values at the first s of the later group. If the high-g value is at least as large there, changing the entire later group to the high g does not decrease the sum. Otherwise changing the entire earlier group to low g does not decrease it. Zero terms with g>k can first be discarded; they form an initial segment. Iterating merges all charged stays into one g without lowering their total.

When no growth is charged, extend this single group to all s=0,…,b−1 for an upper bound. The hockey-stick identity bounds the result by binom(b+k,k−g+1). If a growth is charged, let it have g₀ growths and s₀ stays after it. If its coefficient is zero, the stay-only bound suffices. Otherwise every earlier stay has g≥g₀+1, which the group compression preserves. The charged stays can be extended to s=s₀,…,b−1, since the last stay before that growth has s=s₀. Set N=b+k, N₀=s₀+k, i=k−g+1 and j=k−g₀. The sum, including the growth, is at most
```
binom(N,i) − binom(N₀,i) + binom(N₀,j),   i≤j.
```
With no charged stays the growth alone is already bounded. Otherwise, if the last difference is nonpositive, the expression is bounded by binom(N,i). If it is positive then i<j and i+j<N₀: j is closer to the center of that binomial row. The difference binom(m,j)−binom(m,i) is then nondecreasing for m≥N₀, by Pascal's rule and binom(m,j−1)≥binom(m,i−1) (with the usual zero convention at i=0). Hence in that case the expression is bounded by binom(N,j). Both comparisons give the central coefficient at N.

The marked endpoint itself is within δ; δ≥M/2 is immediate. Exhaustive transfer replay through depth 14 agreed with the global central coefficient when optimizing over growth/stay words and every single-unit placement. This argument keeps the target position rather than summing the separate worst-case Pascal coefficients over all possible injection times.
