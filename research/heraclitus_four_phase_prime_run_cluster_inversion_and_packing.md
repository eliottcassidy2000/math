# Four-phase prime runs: maximal-cluster inversion and weighted packing

The [wheel-to-actual-prime transfer](https://github.com/eliottcassidy2000/math/blob/56a71acff1c51dd2c08a3c004b1d6a0df4d7cd8f/research/gilbreath-wheel-transfer-actual-prime-runs-and-converse.md) bounds a single run. Here is a separate exact transfer: count genuinely different runs rather than counting every translated start as a new occurrence. The proof works on any finite strictly increasing tape; the wheel supplies the arithmetic cost only when the tape consists of consecutive primes.

## Exact seam with varying centers and amplitudes

Use half-gaps and write a phase-zero rail as the periodic word `g,g+d,g,g-d` with integers `0<d<g`. At a named start require at least four points, hence at least three gaps. A maximal cluster begins as far left as possible under extensions by whole four-gap periods and ends when the next prescribed gap fails or the tape ends. Its length L counts points. Each start extends to one such unique cluster at its parameters; parameters themselves are unique because its first two gaps determine g,d.

If two rails overlap for at least three gaps, compare the later rail's first three gaps with the corresponding phase of the earlier rail:

- Phase 0 forces identical parameters, and their union is one cluster.
- Phases 1 and 2 begin with a decrease, whereas a phase-zero rail begins with an increase.
- Phase 3 starts with g-d,g,g+d. Its first two gaps would force the later parameters to be g-d,d, but the later rail's third gap would then be g-d, not g+d.

Consequently distinct maximal clusters share at most two gaps, even when both parameters are allowed to change. Two-gap contact has only the phase-3 parameter switch above, if the parameters differ. The gap-tape witness `5,7,5,3,5,3,1` attains it: the (5,2) rail ends after its fifth gap and the (3,2) rail starts at the fourth gap. This witness is not asserted to be a consecutive-prime block.

For the same parameters, overlapping rails that share at least three points have starts separated by 8kg in raw prime units, and two N-point rails with that separation and sharing at least three points are exactly one (N+4k)-point rail. In particular the marked wheel example r=d=3, whose admissibility exponent jumps from 1/3 to 1, cannot describe two actual runs six units apart: the prescribed first gap 2g is strictly greater than 6. The second prime start would be inside the first gap. This holds for every g>d and already for two-point runs.

## Recovering the number of clusters and packing them

Let A_n count phase-zero starts of runs with at least n points, across any chosen bank of parameters. Let M_n count maximal clusters with at least n points. For n at least 4 the following identities hold on a finite tape:
```
A_n = sum over clusters of max(0, 1 + floor((L-n)/4)).
M_n = A_n - A_(n+4).
```
The first identity follows because the permitted starts in a cluster occur at indices 0,4,8,... up to L-n. The second subtracts off all but its last eligible start. This is an exact transfer from counts of started patterns to counts of maximal distinct occurrences.

From each cluster trim its last two gaps. The remaining intervals have disjoint interiors by the three-gap seam. The raw span of the trimmed interval is 2g(L-3) plus either 0 or 2d, by summing the periodic word from phase zero. Thus on a tape of raw span X and E successive gaps,
```
sum over clusters of 2g(L-3) <= X,
sum over clusters of (L-3) <= E.
```
In particular if every n-point cluster has center at least G(n), then
```
A_n - A_(n+4) <= min(E, X/(2G(n))) / (n-3).
```
The stronger version retains each g and each L. It does not divide the raw start count by n: sufficiently long clusters really do contain several eligible starts.

For a fixed finite amplitude bank on consecutive odd primes up to X, the [single-rail wheel bound](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) gives G(n) at least exp((1/3-o(1))n). To handle a run beginning at a small wheel prime, drop through the first prime above n at the next phase-zero position. This removes at most pi(n)+3 points, or o(n), does not change g, and leaves the required wheel admissibility. The asymptotic error is uniform over a fixed finite amplitude bank. Consequently the number of maximal n-point clusters is at most X exp(-(1/3-o(1))n)/(2(n-3)). This counts actual clusters regardless of whether any corresponding prime-tuple lower bound is known. It is not an upper bound on arbitrary Gilbreath cold runs without a reduction to this gap family.

## Replay

On the 283,145 odd primes through 4,000,000, I found 3,653 phase-zero starts with at least four points and 3,651 maximal clusters. The counts (n,A_n,M_n) for n=4 through 9 were (4,3653,3651), (5,507,506), (6,45,45), (7,8,8), (8,2,2), (9,1,1). A_n and M_n vanish at n=10,11,12. To reproduce: sieve primes, halve consecutive gaps, select starts with first three gaps (g,g+d,g) and 0<d<g, extend forward until failure, and mark it nonmaximal exactly when the preceding four gaps are (g,g+d,g,g-d). This finite replay does not assert the observed maximum holds beyond the search height.
