# The cap-nine wheel ceiling through 47 is exactly 272 gaps

For the alphabet {2,6,10,14,18}, extending the [through-43 ceiling of 277](https://github.com/eliottcassidy2000/math/blob/fc8e779374119bf916f6c252a008465fcc7afc2d/research/nemenyi-gilbreath-cap-nine-wheel-through-43.md) by prime 47 gives **272** gaps. This is an all-height upper bound for actual prime runs, and an exact maximum for this particular finite wheel. It does not assert that a 272-gap run occurs or is admissible at all primes.

I used the independent [13-wheel cut and monotone tree](https://github.com/eliottcassidy2000/math/blob/316974f3bb809ebff363acf234dcef4dd0b203f6/research/shannon-gilbreath-cap-nine-wheel-37-ceiling-287.md). The nine blocked sites modulo 15015 in the half-index coordinate force any run to stay in one cut period. Every additional prime deletes one residue, and all tuples occur via CRT. The longest path in the remaining increasing DAG is the exact bound and cannot increase after a deletion. Descending parent heights therefore prune rigorously. A separate trial-division check for prime starts at or below 47 gives at most four gaps, attained from 47 through 67.

There are exactly two maximizing tuples in the hole order (17,19,23,29,31,37,41,43,47):

| Tuple | Traceback start in half-index | Half span |
|---|---:|---:|
|(8,8,6,9,27,33,29,25,27)|7601|1408|
|(12,15,12,12,14,33,20,25,41)|6005|1408|

The visited-node counts by tuple depth 3 through 9 are 150,166,134,174,86,26,15, including provisional maxima. The degree-47 wheel does not simply refine the two degree-43 extremal tuples: both maximizers change the modulo-31 and modulo-41 phases.

Replay: in the pinned 13-wheel code append 41, 43, 47 to Q, set the last loop to depth=9 only, and replace its old ceiling assertion with `if(best!==272||winners.length!==2)throw Error("ceiling")`. The single-depth search gives the same bound and witnesses; caching across depths is optional. This calculation does not address the prime-2 wall.
