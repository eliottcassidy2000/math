# Finite input depths add exact integer lanes to the named Newton rank law

Start from the [hybrid companion/ramification model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/27c8eeb5f5c8b7f0e4db78412e978124626c12ab/notes/project04-named-newton-hybrid-companion-ramification.md). There are g named native blocks of equal rank d, each with a single input valuation. One integral Newton read must recover all names. A block may receive one fractional tag, one companion and repetitions of it. Ramification index E is given. Now additionally suppose every finite input depth lies in {0,…,H}, with H≥1, and permit integer shifts from 0 through S on top of fractional tags in [0,1).

**Exact minimum rank:** buy the g cheapest marginal slots of weight b·2^j with **K E φ(b)** copies of each (b,j), and multiply by d, where
```
K = floor(S/(H+1))+1   if any input block may be zero (depth infinity);
K = floor(S/H)+1       if all input blocks are nonzero.
```
One shift range works uniformly at every fractional tag. This is a tradeoff between prior depth bound, allowed translation of slopes, coefficient ramification, and direct-sum rank. It does not infer a finite depth bound from an actual source.

## Lower bound by interval overlap

Fix a single fractional tag of least companion degree b. A named block with integer shift s can contribute at any integer slope in [s,s+H] in that fractional channel; its normalized multiplicity is a positive integer in units of bd. Partition the allowed starts into K consecutive buckets of H+1 starts if zero is allowed, or H starts if not.

In a bucket of H+1 possible starts, all the slope intervals share at least one integer slope. If two subsets of the names in that bucket had the same weight, put one subset at that common slope and leave every other member zero; then use the other subset instead. Both give the same Newton slopes, including the total number of zero roots. Hold all other names fixed. Thus the weights must have distinct subset sums. In the nonzero case a bucket has only H starts, so the intervals share **two** slopes. Put the first subset at the first shared slope and its complement at the second; again swapping to the competing subset gives the same read. This proves the same distinct-subset-sum necessity without using zero. In either case m names in a bucket cost at least bd(2^m−1).

The multiplication-by-E tag count gives Eφ(b) possible fractional tags of least degree b. Summing the bucket lower bounds converts each tag to K copies of the binary marginal slots. A companion larger than the least degree still carries an integer multiple of bd and cannot beat this bound.

## Attainment, including the shared endpoint

For zero-allowed inputs put bucket shifts at multiples of H+1. Their finite slope ranges are disjoint. Use binary weights inside each bucket; decoding each finite slope identifies its subset of names, and the missing names are precisely the zero blocks.

For nonzero inputs put shifts at multiples of H. Successive ranges now touch at exactly one integer slope. Decode from left to right. At a bucket's left endpoint subtract the already recovered contribution from its predecessor. Every slope strictly below the bucket's right endpoint then reads only this bucket, so binary weights identify each subset there. All remaining names in the bucket are nonzero and therefore **must** sit at its right endpoint. Their known contribution can be subtracted in the next bucket. The extra lane comes from this exact conservation rule: a name not seen earlier cannot disappear. Empty buckets cause no difficulty.

The g cheapest slots are feasible because each bucket purchases an initial segment of its increasing binary sequence. For example, H=2, S=4, E=1 and three names cost 3d when inputs are all nonzero, versus 4d when zero blocks are allowed. With S=0 the original unbounded-slope rank law is recovered. This is a single-read Newton-polygon result with names available at preprocessing, not a Lean rebuild or universal scalar descent.
