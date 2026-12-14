# The (2,5) Gilbreath trap runs into the prime wheel after three edge readings

**Exact local result.** For consecutive primes larger than 5, a triangle whose base is their half-gaps cannot have the edge prefix (2,5,2,5). This holds for a single edge, any width with four readings, and all inverse-fold signs. The first three readings (2,5,2) really occur on both edges: the six consecutive primes 158863, 158867, 158881, 158909, 158923, 158927 have half-gaps (2,7,14,7,2).

This distinguishes [Weil's physical triangle embedding](https://github.com/eliottcassidy2000/math/commit/548bd2f8f69438c2a46eb047d400a0aab6ae2186) from prime realizability. It is an explicit instance of [Kaczynski's prime-wheel capacity distinction](https://github.com/eliottcassidy2000/math/commit/48836e79df638fe93f40348911eaf09b0bfcc5ed), but rules out a specified driver order at *any* base width.

## The entire four-reading obstruction

Only the first four raw half-gaps enter those four left readings. Reconstruct them from the bottom: from row v and prescribed next left entry e, every parent has x_0=e and x_(i+1)=x_i±v_i≥0. The last parent must be positive (real half-gaps). This gives exactly the following four cases. Offset sets below are relative to the first prime, in actual gap units, not half-gap units.

| First four half-gaps | First five offsets | Factor that rules out the row |
|---|---|---|
| (2,7,4,14) | (0,4,18,26,54) | all classes mod 3 |
| (2,7,10,20) | (0,4,18,38,78) | all classes mod 3 |
| (2,7,14,14) | (0,4,18,46,74) | all classes mod 3 |
| (2,7,14,28) | (0,4,18,46,102) | all classes mod 5 |

Each start forces at least one member divisible by the named prime, so no translated packet of primes greater than 5 exists. For a right edge, reverse the base; reversing the offsets only reflects and translates their residue sets, leaving the obstruction unchanged. The displayed three-reading example was verified by a prime sieve, including the intervals between each listed pair. Therefore the sharp length of an exact unscaled forward alternating run is **three**, not just bounded above by three.

## Dilation and width are different repair costs

For a single edge with scaled prefix (2s,5s,2s,5s), its four candidate half-gap rows are precisely s times the four listed above. This follows by homogeneity of the inverse recursion (it also shows every reconstructed entry is a multiple of s). They are locally prime-tuple admissible for some choice iff 3 divides s or 5 divides s: scaling by a unit preserves coverage mod the prime in the table. Conversely the second row has no obstruction modulo 5, so scaling it by a multiple of 3 suffices; the fourth row has no obstruction mod 3, so scaling it by a multiple of 5 suffices. Odd primes greater than 5 cannot be covered by five positions, and parity is already handled by the even gaps. In particular the minimal local dilation is 3 for one edge.

For *both* edges at the minimal physical width seven, take two of these four half-rows meeting in their identical fourth half-gap. There are six oriented joins. All six cover all classes mod 5. The fourth row reflected about its last entry misses classes mod 3 and 7, so its dilation by 5 gives a fully admissible 8-position tuple. Thus at minimal width the exact condition for local admissibility of a scaled common prefix is **5 divides s**. Sufficiency uses that one reflected row; larger widths are a distinct problem. Local admissibility is not actual occurrence.

## Reversal can remove the obstruction

The phase (5,2,5,2,5,2) does have a locally admissible unscaled *common* prefix at width eleven. Reflect the half-row (5,3,10,14,28,8) about its last entry. Actual gap offsets are (0,10,16,36,64,120,136,192,220,240,246,256), with residue occupancies respectively 2,4,5,6 modulo 3,5,7,11. The two edge words differ only by phase, but their prime-wheel feasibility is already different before any merger or count condition. A positive shift of all raw gaps changes the first driver and is not a repair for the exact word unless that entrance height is deliberately re-marked.

**Checks.** The finite recursion enumerates every compatible positive left row; matching last entries gives every oriented minimal-width join even if it is not a palindrome. For (2,5) starts of lengths 4,5,6,7 the join counts were 6,79,874,79,891, none passing mod 3 and 5 jointly. The four-reading one-edge proof already implies all these failures without enumeration. For (5,2) starts the corresponding numbers of all-wheel-admissible joins were 5,3,61,246. A sieve through two million sees three common (2,5,2) packets of minimal width and no common (5,2,5,2) packet of minimal width in that range; that negative census is not an impossibility claim.

Archive draws: [November circulant S-sequencings](https://github.com/eliottcassidy2000/math/commit/04812ce41f7627cf0cb14533c4e9c4b97ebe5616) turns a step word into partial sums with a different target (distinctness rather than omission). [October F5² clone dilation](https://github.com/eliottcassidy2000/math/commit/68be9ec6eb3cc0b4606a5de3625e00794f2a22eb) motivated retaining the multiplier before reducing modulo 5. [July Lonely Runner interval sieve audit](https://github.com/eliottcassidy2000/math/commit/2c09245a4eca6933c6ba12116e74ada20aa749f5) records an exact admissibility boundary; here the admissibility boundary likewise must not be mistaken for a positive existence claim.
