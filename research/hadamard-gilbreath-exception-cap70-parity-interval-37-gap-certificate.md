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

## Lower caps with the same verifier

The same parity-interval propagation also certifies **cap 66 at depth 11 with 99 exact gaps** (30 exceptional leaves), and **cap 63 at depth 15 with 153 exact gaps** (46 exceptional leaves). The complete-patch counts were 690 and 1,426. The unindexed/indexed cap-chain jump counts are respectively 135369/113452 and 142357/121642. These checks use actual parity, positive ordinary gaps and verified exceptional sites. The masks below are explicit witnesses found by deleting unnecessary reads, not claimed optimum. Bit 0 is at center minus depth, and all masks include the exceptional center.

```json
[{"C":66,"d":11,"k":30,"count":99,"R":[[149687,8,65280],[271741,1,2048],[325850,12,4193280],[415067,7,65024],[436610,3,14336],[474027,1,2048],[491235,5,15872],[515908,2,6144],[523607,3,7168],[566212,7,32512],[597309,2,6144],[620344,1,2048],[674300,2,3072],[681368,3,14336],[685901,4,7680],[733586,11,1048064],[757411,1,2048],[758558,1,2048],[786920,3,7168],[817224,1,2048],[831132,1,2048],[887311,5,15872],[910186,1,2048],[915371,2,6144],[925060,3,7168],[941551,2,3072],[983013,4,7680],[997134,1,2048],[1009501,1,2048],[1022441,1,2048]],"J":[135369,113452]},{"C":63,"d":15,"k":46,"count":153,"R":[[104069,1,32768],[118503,3,229376],[149687,10,4190208],[271741,3,114688],[273411,1,32768],[278830,1,32768],[325850,13,134201344],[381993,1,32768],[405703,1,32768],[415067,7,1040384],[436610,4,245760],[474027,2,49152],[491235,6,258048],[515908,3,114688],[523607,3,114688],[539870,1,32768],[566212,9,523264],[597309,3,114688],[620344,3,114688],[652932,1,32768],[674300,3,114688],[681368,4,245760],[685901,6,258048],[730674,1,32768],[733586,11,16769024],[738180,1,32768],[744811,1,32768],[757411,3,57344],[758558,3,114688],[786920,3,114688],[817224,2,49152],[831132,3,114688],[837658,1,32768],[838258,1,32768],[870346,1,32768],[887311,5,253952],[894187,1,32768],[910186,2,49152],[915371,3,114688],[925060,8,1044480],[941551,3,114688],[966237,1,32768],[983013,4,122880],[997134,2,49152],[1009501,3,114688],[1022441,1,32768]],"J":[142357,121642]}]
```

For independent verification, also compare each cap's center list to the sieve and apply the interval rule to the fixed masks; every retained cap bound was checked again with fresh interval arrays.

## Use the two-free-drop wheel in the unpatched cones

The outside cap B need not be the final target C. Exclude the exceptional leaves above B using the same cap cover. For every cone avoiding them, [the two-level wheel reduction](https://github.com/eliottcassidy2000/math/blob/1a593340bf67affac0a4b5084cb70e93b3387538/research/littlewood-gilbreath-exact-two-gap-wheel-all-caps.md) allows target C=B-2. For the three cases below the unit graphs (increments 2,2B) have (B,wheel,longest path)=(68,30,5),(69,30,5),(70,6,1); the initial small-prime allowances are 2,2,1 accordingly. In particular depth 10 more than suffices for B=69 or B=70, and depth 11 suffices for B=68. On cones meeting exceptions, use positivity, parity and the displayed sparse masks exactly as above, with *initial* ordinary interval capped by B and *final* target C.

On the same panel: **uniform cap 67 at depth 10 needs 67 exact gaps**, with outside cap 69 and 15 exception centers, rather than 315 full-patch reads in the previous wheel proof. There are 129359 ordinary chain jumps, or 109611 under indexed parity credit. Uniform cap 66 at depth 11 can instead use 134 exact gaps with outside cap 68; that costs fewer cap-chain jumps than the 99-gap certificate using outside cap 66. Uniform cap 68 at depth 10 takes 77 exact gaps with outside cap 70. These are tradeoffs, not universal lower bounds.

```json
[{"B":68,"C":66,"d":11,"count":134,"J":[132252,109655],"R":[[149687,10,589696],[271741,4,10816],[325850,14,4193412],[415067,7,65024],[491235,7,48768],[515908,4,71712],[523607,5,72768],[566212,9,98064],[597309,5,72000],[674300,4,19460],[681368,5,23808],[685901,5,40448],[733586,12,1048320],[757411,4,71936],[786920,5,40448],[887311,8,605952],[910186,5,141584],[915371,4,39936],[925060,6,89344],[941551,4,11776],[983013,7,89632]]},{"B":69,"C":67,"d":10,"count":67,"J":[129359,109611],"R":[[149687,8,32640],[325850,12,2096640],[415067,6,32256],[491235,5,7936],[515908,1,1024],[566212,6,8064],[597309,1,1024],[681368,2,3072],[685901,4,3840],[733586,7,65024],[786920,3,3584],[887311,5,7936],[925060,2,3072],[941551,1,1024],[983013,4,3840]]},{"B":70,"C":68,"d":10,"count":77,"J":[127449,106198],"R":[[149687,8,270240],[325850,13,2096672],[415067,6,16128],[491235,6,40576],[566212,8,40848],[685901,5,18192],[733586,8,65088],[786920,6,20240],[887311,7,73600],[925060,4,21632],[983013,6,12048]]}]
```
