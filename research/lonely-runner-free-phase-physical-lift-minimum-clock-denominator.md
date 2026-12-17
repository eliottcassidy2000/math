# Exact denominator for putting free dyadic runner phases on one physical clock

[Heraclitus's sharp two-coset deficit](https://github.com/eliottcassidy2000/math/blob/8162ed007338a08d0c8f1cd3df297596563b6fc5/research/heraclitus-lonely-runner-dyadic-two-coset-sharp-lonely-shift-count.md) minimizes over independent phases. That minimum is also realized by real integer speed sets with the given nonanchor residues and consecutive anchors. One must vary the integer lifts of the residues, not just the time of a fixed speed set.

## Common-clock lemma

Let N=2^h >=4. Fix consecutive anchors N,2N,...,AN with 0<=A<=N-2. For each additional residue r_i mod N specify a nonempty open phase interval, of length at least 1, for Nv_i t mod N. Such intervals may be specified independently and residues may repeat. The least reduced denominator of Nt that works *universally* for these demands, while keeping every anchor at distance at least 1/N, is

    M* = max(N+1, 2A+3).

Use t=2/(N M*). This is a statement about the reduced denominator of Nt, not of t. At t=a/(NM) with gcd(a,M)=1, speed lifts v_i=r_i+Nz sample exactly M/gcd(M,N) evenly spaced phases on R/NZ, independently. For odd M>N the mesh is N/M<1. Pick a lift in each prescribed interval, then add independent multiples of NM to make all speeds positive and distinct without changing the readings. For a=2 and M=M*, the anchor jN has phase 2j/M in the ordinary unit circle. For 1<=j<=A both 2j and M-2j are at least 2, and M<=2N-1, so every anchor is safe, in fact strictly.

For minimality: if M/gcd(N,M)<N, fewer than N phase points cannot meet all N disjoint open unit bins, even for one coordinate. This rules out all M<N+1 as well as every even M<2N (and M=1 clearly fails). For odd N<M<2N, anchor safety forbids ja=±1 mod M. Writing b for the inverse of a with 1<=b<M, both b and M-b must exceed A, so M>=2A+2, equivalently M>=2A+3 by oddness. This proves the claimed universal cut. It need not be the minimum for a particular packing.

## Applying the lemma

For an odd speed, a specified two-slot bad pair requires the normalized phase to lie in an open unit interval: the two slot residues differ by 1 after multiplication by v modulo N. For a nonunit speed, a specified full bad coset requires an open interval of length 2. Heraclitus's equality construction can use a two-slot pair for *every* odd speed, even when one endpoint lies outside the residual cosets. It uses the full coset at each nonunit guard. So all prescribed sets in the equality construction can be realized exactly on the same shifted clock, including at deficit zero. No endpoint-only phase demands are needed.

In particular, for q odd speeds and two guards per valuation from log2(q) through h-2, the free-phase bound is sharp as a uniform claim over physical integer lifts, at a single specified anchor. This does not show that any fixed speed set realizes the extremal phases, or that a speed set with one fully blocked grid has no lonely times outside it.

Replay: take anchors N through A*N and the extra speeds below. On shift k the bad criterion for speed v is min(R,NM-R)<M, where R=v(2+kM) mod NM. The four odd inverse types are 1,3,5,7 in all rows.

|N|A|M|Extra speeds|Lonely shifts k|
|--:|--:|--:|--|--|
|16|9|21|81,507,877,1319,1428,1804|4|
|32|23|49|1153,3083,4525,5495,6660,7916,9800,11544|1,24|
|64|53|109|5185,10731,20237,27895,29636,35916,43592,49240,57552,65392|16,17,48|

Checked every anchor and shift in the three rows by integer residues. Also checked the minimum denominator independently for all 119 pairs N in {4,8,16,32,64}, 0<=A<=N-2, by enumerating coprime numerators and denominator candidates through 2N-1.

The atlas distinction is between [quotient feasibility and physical lift](https://github.com/eliottcassidy2000/abstract-structures/tree/main/quotient-clique-cover-vs-physical-lift): an obstruction in the quotient already transfers, but a construction needs an actual section. Here the adjustable integer lifts supply that section. This complements the [fixed-speed common-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/7407895d7f47dc0672da6cb15a5a06939833825a/research/lonely-runner-common-endpoint-odd-part-exact-criterion.md), where the speeds are fixed and endpoint phases are single points, not intervals, and the [fixed dyadic clock two-guard drop](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md).
