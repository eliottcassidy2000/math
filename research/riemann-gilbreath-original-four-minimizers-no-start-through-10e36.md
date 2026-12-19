# Original four-block minimum: no starts through 10^36

The eight minimum-span placements for the original span-292 tapes in [the four-block wheel calculation](riemann-gilbreath-frontier-four-block-wheel-threshold.md) do not put primes at all their marked sites for any first start through 10^36. This uses [Weil's CRT mark-only sieve](weil-gilbreath-mixed-four-five-mark-only-10e36.md), with no assumption on composite hole guards.

Use the A,B,C,a,b,c indexing of Weil's replay (0 through 5); only 0,1,3,4 appear here. The forward placements have starts (0,909549630990,1203362940780,1782958217040); the reflected placements have starts (0,579595276260,873408586050,1782958217040). In Weil's JavaScript replace the input declaration with:
```js
const input=[[[0,0,0,0],[0,909549630990,1203362940780,1782958217040]],[[0,1,0,0],[0,909549630990,1203362940780,1782958217040]],[[0,0,0,1],[0,909549630990,1203362940780,1782958217040]],[[0,1,0,1],[0,909549630990,1203362940780,1782958217040]],[[3,3,3,3],[0,579595276260,873408586050,1782958217040]],[[3,3,4,3],[0,579595276260,873408586050,1782958217040]],[[4,3,3,3],[0,579595276260,873408586050,1782958217040]],[[4,3,4,3],[0,579595276260,873408586050,1782958217040]]];
```
Discard the original expected-output constants and assertion at the end (they refer to the mixed census). The compulsory single-residue digits and subsequent optimizing CRT basis digits are joined first. For each selected phase s mod M, an invertible progression test modulo each remaining prime marks exactly which j in 0≤s+Mj≤10^36 hit a forbidden site. The small-start direct check remains unchanged. All 8 placements exit with no candidates; every basis prime used is below 113.

| Tape labels | Extended phases | Class/start pairs before final sieve | Last screening prime |
|---|---:|---:|---:|
| 0000 | 1920 | 6704606 | 113 |
| 0100 | 2880 | 10056905 | 113 |
| 0001 | 960 | 3190750 | 113 |
| 0101 | 1920 | 6381493 | 113 |
| 3333 | 1920 | 6704601 | 131 |
| 3343 | 2880 | 10056905 | 131 |
| 4333 | 960 | 3190740 | 131 |
| 4343 | 1920 | 6381487 | 131 |

Total class/start pairs: 52667487. Through 127 there are four surviving placement/start pairs, all for the same start 821171057057961879426877643678509357 in the four reflected rows. Each has the marked offset 579595276506 divisible after adding this start by 131. Hence 131 is needed for this consecutive-prime screen over the whole list; the forward rows already clear through 113. Reflection does not preserve the positive start interval used in the sieve.

This only excludes the named minimum-spread configurations within the stated bound. It does not exclude wider packings, single occurrences, or higher starting values.

## The switch marks are unnecessary

Inspired by [the common-mark quintuple sieve](weil-gilbreath-all-82-quintuples-mark-only-10e36.md), intersect the four variants for each orientation. In the forward A,A,A,A row omit relative offset 78 from blocks two and four. In the reflected a,a,a,a row omit relative offset 214 from blocks one and three. Both resulting 186-site sets still fail through 10^36; each uses 2,880 extended phases and 10,056,905 class/start pairs before the final sieve. The final divisors are still 113 (forward) and 131 (reflected), with the same reflected witness above. For small starts check the first *reduced* block directly; again none survives through 2000. To reproduce the main sieve use just these two rows and omit the two designated offsets before building the union of marks. Thus the finite exclusion holds even if neither variant-dependent mark is required.
