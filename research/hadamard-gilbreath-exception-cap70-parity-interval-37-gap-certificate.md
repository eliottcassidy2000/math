# Cap 70 at depth six from 37 exact gaps, parity, and a cap cover

[Gauss's 11 exceptional slots](https://github.com/eliottcassidy2000/math/blob/d565ae0290ae72b31c239a7fef1a7853d92ca9ea/research/gauss-gilbreath-exception-patch-cap-depth-frontier.md) on the genuine million-half-gap panel can be certified with **37 exact gap values** instead of reading all 143 values in their dependency patches. Pay for an ordinary-region cap cover between the exceptional *gaps*, not just between patch endpoints, so all unmeasured ordinary leaves within patches have the same cap 70. Their supplied parity and positivity give an exact step-two interval from 1 or 2 through 69 or 70. Keep each exceptional value exact. Absolute difference propagates enclosing intervals even when parent cones overlap.

For two parent intervals with extrema L_i,U_i, and child parity p, use
```
hi = max(U_0 - L_1, U_1 - L_0)
lo = max(0, L_0 - U_1, L_1 - U_0), rounded up to parity p.
```
The upper bound already has parity p because parent extrema share their own parities. Overlap does not affect this upper proof: relaxing dependencies only enlarges the allowed input pair. Therefore a successful propagation applies to every completion satisfying the cap cover, parity tape and named observations. Cones without an exceptional leaf are bounded by 70 from the start.

Each patch is centered at the zero-based exceptional index e and has local offsets 0 through 12 for original indices e-6 through e+6. These are widely disjoint on this panel. Search all 4096 subsets containing the center separately in each patch and propagate six times. The surviving selected reads are:
```json
[[149687,74,6,[3,4,5,6,7,8]],[325850,77,6,[5,6,7,8,9,10]],[415067,73,2,[5,6]],[491235,74,3,[6,7,8]],[566212,76,4,[5,6,7,8]],[685901,71,1,[6]],[733586,77,5,[5,6,7,8,9]],[786920,72,1,[6]],[887311,75,5,[4,5,6,7,8]],[925060,71,1,[6]],[983013,77,3,[5,6,7]]]
```
Each row is (center, actual center height, number of exact reads, local exact-read offsets). The 37 is minimal for this particular interval propagation with the center required exact, not a claim about all possible certificates. A further explicit trade is **28 exact reads plus nine individual non-parity digits**. Use the same exact centers; supplementary masks/offsets are below, where sentinel 64 means an exact read, while 2,4,8,16 are actual one-digit masks. Initialize each ordinary leaf to the least and greatest positive values at most 70 that agree with the given parity and any selected bit. Then replay the same inequalities.
```json
[[149687,[[3,8],[4,64],[5,64],[7,64],[8,64]]],[325850,[[5,16],[7,64],[8,64],[9,64],[10,64]]],[415067,[[5,2]]],[491235,[[7,64],[8,2]]],[566212,[[5,4],[7,64],[8,4]]],[685901,[]],[733586,[[5,64],[7,64],[8,64],[9,64]]],[786920,[]],[887311,[[4,8],[5,64],[7,64],[8,4]]],[925060,[]],[983013,[[5,64],[7,16]]]]
```

The ordinary ranges need **127449** prime-chain jumps without using parity for the chain. With correctly supplied endpoint ranks and parity, [indexed parity span credit](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md) reduces this to **106198** jumps. Count both before subtracting any already verified endpoints. The eleven exceptional pairs are verified separately. The unindexed comparison with the previous full patch proof trades 13 extra chain jumps for 106 fewer exact gap values. The indexed count is a different observation model and does not include actually certifying the ranks. No binary reset or extrapolation follows from the depth-six cap alone.

## Replay pseudocode

1. Sieve through 16,290,089 and construct half-gaps between successive primes from 3. Verify there are 1,048,576 gaps, and select exactly the eleven exceeding 70.
2. For every listed center, initialize all 13 leaves with the specified reads and unmeasured intervals. For each of six rounds, compute parity from parent intervals, then the two indicated bounds. Check the seven remaining upper endpoints are at most 70.
3. Outside the eleven exceptional *single gaps*, greedily jump to the farthest prime with total length at most 140, or in the indexed model the farthest with half-span minus the sum of unavoidable lower bounds at most 70 minus the largest such lower bound. Those unavoidable bounds are 1 at odd slots and 2 at even ones. Restart at the far endpoint of each exact exceptional gap.
