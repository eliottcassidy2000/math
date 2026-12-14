# Exact prime-wheel choices at the one- and two-hot Gilbreath thresholds

A normalized gap digit is (p_(i+1)-p_i)/2−1, and hot means digit at least 4. In this note a wheel is any list of prime admissibility tests for the raw offset word, not necessarily a consecutive initial segment of the primes. Depth d refers to the apex of a window of d+1 normalized gaps. A wheel excludes a word when at least one tested prime has all of its residues occupied by the offsets.

## Two hot gaps at depth 38

Let B={3,5,7,23}. For raw cap 8, the good wheels are exactly those that contain B and contain **at least two of 11,13,17**. The three minimum wheels are the three corresponding six-prime sets.

For raw cap 9, the same rule holds and there is one more condition: **at least one of 11,19**. Inclusion-minimal choices beyond B are {11,13}, {11,17}, and {13,17,19}; the last is larger without containing either of the first two. In particular the wheel {3,5,7,11,13,23}, [observed by Ramanujan](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21), is not the unique minimum. This differs from [Hadamard's four-hot example](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290), which has a single interchangeable pair.

Here are literal witnesses, each having a nonbinary apex and **exactly** the listed exhausted primes. They show no unlisted larger prime can rescue an omission:
```
 3       000301103213114400030330303313022203033
 5       202122013132131202212223131013104021802
 7       012021012322212021201322212021024322812
23       010132122322212021087012310123222123101
11,13    321021232101321312322120210750123212232
13,17    313210123213123210132122232101202108402
11,17    212322132120123210132107801321012321021
11,19    321232120123210132197013212223221232101  (cap 9 only)
```
The theorem is the minimal exhaustion hypergraph. Filter by the mandatory B and list the exact exhaustion sets of all remaining bad words; every such set contains one of the displayed pairs. At cap 8 there were 5,092 surviving bad words and 13 distinct exhaustion sets; at cap 9 there were 5,810 words and 15 sets. Primes above 40 can never be exhausted by the 40 offsets. The depth is sharp in the all-prime admissibility model: `01013212232221202108701231012322212312` has height 2 at depth 37 and passes every prime test.

## One hot gap

| Raw cap | Exact first binary depth under all-prime admissibility | Indispensable and sufficient primes | Fully admissible height-two predecessor |
|---:|---:|:---|:---|
|7|26|3,5,7,11,13,17|`32131231313212232221202107`|
|8|26|3,5,7,11,13,17|`22122022212322132131232108`|
|9|30|3,5,7,11,13|`223212202221231012321922122322`|

The proof uses literal singleton exhaustions for all the listed primes and exact rejection by their union. The disappearance of 17 here is not a monotonicity contradiction: the question is being asked at a later depth.

## Replay and boundary

The search is exhaustive by canonical bad-parent ownership. At width at least six, a bad word has a bad parent by deleting its first or last site of the gap word: the two parent apices cannot both lie in {0,1}. Choose the parent obtained by deleting the last digit whenever that parent is bad; otherwise choose the other. The prefix apex is read off while prepending via the left antidiagonal. Seed with every admissible width-five word reached by appending only (without earlier apex pruning); both hot counts and wheel tests pass to subwords. At a leaf use a second, literal absolute-difference computation and recompute the whole exhaustion set from the raw offsets. Offset physical scaling by 2 makes no difference for odd primes. The prime 2 is irrelevant because the physical sites are all odd after an odd translation.

This is a fixed cap, quota and depth result, not an assertion that every such admissible word occurs as consecutive primes. Even a fully admissible sharp predecessor remains only an arithmetic candidate until primality is supplied. The prime-3 edge and unbounded raw gaps are not controlled.
