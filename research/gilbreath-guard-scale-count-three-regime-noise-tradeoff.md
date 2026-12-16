# Exact guard scale versus count, with bounded noise and bad reports

This combines the [sharp scale for one bounded-noise guard](https://github.com/eliottcassidy2000/math/blob/e8e8f0627a54669a7a4b416e3e8e9b0899ba3dfa/research/gauss-gilbreath-single-guard-sharp-additive-error-scales.md) and the [sharp arbitrary-error guard count](https://github.com/eliottcassidy2000/math/blob/6933ef8cda533426bfb72dcb492a005c547440a6/research/gilbreath-fractional-guards-sharp-streaming-fault-budget.md). It concerns a general nonnegative integer wall tape, not the extra odd-wall promise.

Scale by a positive integer L, use fixed initial nonnegative integer guards, and at each fold allow s erasures and f arbitrary wrong reports. Each other report may have arbitrary integer additive error in [−e,e]. Write d=2f+s+1. The exact minimum number of guards for full streaming recovery is

| Scale L | Minimum guards |
|---|---:|
| L≤2e | impossible |
| L=2e+1 | 2d |
| 2e+2≤L≤4e+2 | ceil(3d/2) |
| L≥4e+3 | d |

Counts are for separate guard reports. Recompute the clean states after each recovered wall entry, rather than propagating noisy heights. No estimate for actual consecutive primes is asserted.

## One fold: count coordinates whose noise ranges do not overlap

At known guard g the clean response to b is |g−Lb|. Two heights b,b' can coexist in an observation with the specified faults iff they differ by more than 2e in at most 2f+s coordinates. Indeed close coordinates have an intersecting integer noise interval. Of the other coordinates erase up to s, then put at most f disagreements on each side. The reverse direction follows because at a well-separated nonerased coordinate at least one side must pay an arbitrary error. Thus exact decoding requires at least d well-separated coordinates for every pair. This condition suffices at each fold and can be iterated from known initial guards. A candidate height can be found by testing the integer intervals allowed by each report; at least one bounded-noise report is present under the useful budgets.

If g does not lie between Lb and Lb', the clean responses differ by L|b−b'|. If it does, the difference is |2g−L(b+b')|. Think of b+b' only as the midpoint label. These formulas agree at the endpoints.

## Lower bounds from three genuine fold continuations

L≤2e fails even for adjacent heights, by the Lipschitz bound L for every response. For larger L run the common wall prefix 1 repeatedly. Every guard reaches [0,L], since above L the fold subtracts L. One more such step replaces every g therein by L−g. Both states must be prepared for every next wall height.

Compare heights (0,1) at the first state, (0,2) at the first state, and (0,2) at the reflected state. A guard distinguishes these three pairs under bounded noise respectively when

    A: |2g−L| > 2e,
    B: g ≤ L−e−1,
    C: g ≥ e+1.

Each test needs d distinguishing guards. For L=2e+1, B and C are disjoint, requiring at least 2d. For L≤4e+2 no guard can satisfy A,B,C together: on B∩C the left side of A is at most L−2e−2≤2e. Every guard counts for at most two tests, requiring ceil(3d/2). At all scales the single-pair bound is d.

These continuations are realizable, not merely formal inputs to the guard recurrence. For any prescribed nonnegative finite boundary word b₀,…,b_t, start with a_i=Σ_(j=0,…,i) binom(i,j)b_j. Every ordinary forward-difference row is nonnegative, with its left entry equal to the corresponding b_j, so it coincides with the absolute-difference row.

## Sharp constructions

At L≥2e+1, an integral guard (multiple of L) distinguishes every odd midpoint label. For an even midpoint label only the integral parity class of its midpoint can fail by equality; the opposite class always distinguishes. The two integral parity classes move together by the same possible parity flip at each fold. Thus d guards from each class attain the minimum-scale bound.

At L≥2e+2, a third class of guards has starting residue floor(L/2) modulo L (or its negative). It always distinguishes an even midpoint label: the distance of 2g from the even multiples of L is at least 2floor(L/2)>2e, and its phase changes only by sign. Any two of the three group sizes can sum to at least d with total ceil(3d/2) (take them as equal as possible with the smaller group unique when d is odd). Odd labels use the two integral groups; even labels use the better integral group and the third group.

At L≥4e+3, residue e+1 modulo L works for all midpoint labels, since 2(e+1) is farther than 2e from both neighboring multiples of L. Use d such reports. The starts can be distinct within each group by adding suitable multiples of L (even multiples for an integral parity class).

For example, bounded error ±1, one erased report and one arbitrary error give d=4. Scale 3 needs eight guards, scales 4–6 need six, and scale 7 or above needs just four.
