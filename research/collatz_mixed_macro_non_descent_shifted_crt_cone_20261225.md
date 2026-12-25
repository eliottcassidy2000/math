# Shifted endpoint CRT excludes non-descending mixed-macro cone through s=27

2026-12-25. Companion to [interior CRT joined replay](https://github.com/eliottcassidy2000/math/commit/b8925e962a561998bc3de924fa417901e975fa0a), [Heraclitus signed cone](https://github.com/eliottcassidy2000/each-problem/commit/90cd09e55368d7227fceb14507358bb0ac2eadf2), [Shannon greedy suffix](https://github.com/eliottcassidy2000/each-problem/commit/7db426ab88d1b5c7ad7c28faf6dcb8b1de6fdda1), and [Dirichlet non-descent correction](https://github.com/eliottcassidy2000/each-problem/commit/bea7dfc002516fcfb85caa0840b5671d146fa8ab).

## Result

For a positive odd physical start x>=2^86, consider any one macro of j rising {110,101} shortcut triples followed by arbitrary {0,10} cooling blocks, whose total multiplier alpha=e^(-g)<1 and whose exit is >=x. Then necessarily
 j >= 41,089,796,339,270,375,087,803,906.
This is only for this specific macro language, with starting height at least 2^86. It is a stronger target than a fixed-cycle exclusion at the same height, because a positive endpoint shift is allowed.

Proof: let delta=exit-x>=0 an integer. The exact budget has delta+(1-alpha)(x+7)+alpha D+8 beta+E=8, with D the weighted rising loss, beta the cooling slope and E the true discounted cooling loss. Hence g<8/(X-1), X=2^86, even without cycle equality. All signed cone arguments based solely on this thin gap condition and positivity of L,K apply as in Heraclitus. In particular coefficient a,b>=1, b=a+s with s>=1, a>=s+1; s<=23 impossible, and for s=24,...,27 only a=s+1,b=2s+1 are possible. The bound 2d-27h>8/(X-1), with the signed cone notation of Heraclitus (d=e-f,h=f-d), is certified by exactly the same 100-decimal rational log enclosures; indeed this inequality holds for every s<=73. Any feasible cone point in these rungs has j>=2K-L enormous because L=3j+2t+c,K=2j+t. Its cooling length is also enormous, since beta<(8/9)^j and each cooling block reduces by at most factor 1/2; therefore the last 16 cooling blocks exist and the first 29 rising triples ending odd exist. We may use the joined prefix and suffix condition.

For a fixed delta, the exact necessary test at depth d becomes
 (x+7)g_lo/(S+g_lo)+(1-g_hi/S)N_d/(4*9^d)+W_16(x+delta)<=8-delta.
The bound on initial slack with x=X and zero rising loss is 8-(X+7)g_lo/(S+g_lo); for s=24,25,26 it is strictly below 1, and for s=27 it lies between 1 and 2. Thus the only possible delta values are 0 for the first three, and 0 or 1 for the fourth. These comparisons are exact cross-multiplied integers, not reliance on displayed decimals.

For delta=0 use the already published interior CRT replay. For delta>0 the same monotone CRT argument applies, but with endpoint x+delta: if residual slack is so small that r initial reverse 10's are necessary, then x+delta=1 mod3^r. In h=(x+5)/2 this is 2h=6-delta mod3^r. The cap now is x<=floor((8-delta)(S+g_lo)/g_lo)-7. When the resulting progression is singleton, evaluate its actual W16(x+delta) and rise continuation. Every change is necessary for actual positive non-descent, not just a fixed point.

## Independent exact results

|s|delta|nodes|joined depth-29 survivors|maximum odd-endpoint rises|
|---:|---:|---:|---:|---:|
|24|0|363|0|none|
|25|0|241257|1|29|
|26|0|7601981|554|33|
|27|0|58304207|20180|35|
|27|1|41|0|none|
|28|1|75681|0|none|
|29|1|3982671|220|33|
|31|2|19157|1|29|

Only the first five rows are needed for the asserted lower bound; the last three are extra positive-shift branch exclusions, not overall exclusions of their cone rungs. Euler independently excluded s=27,delta=0 using the stronger W48 and depth-35 continuation. Our W16 bank is larger but its maximum observed rise count is still 35, so no candidate can achieve the cone's required j. An even final rise endpoint adds at most one and cannot affect this huge separation.

Hence every such non-descending macro has s>=28,a>=29,b>=57 and j>=29(2K_U-L_U)+57(2K_V-L_V), giving the displayed bound. No statement about smaller x, multiple rising-cooling phases, or noncontracting macros follows.

## Replay

[BigInt source](https://github.com/eliottcassidy2000/math/commit/637be590950f8d18e9ef8473d07098b1a04126b0). Run with arguments first s, last s, delta (e.g. 27 27 1). The delta-0 code matches the earlier replay. Exact gap inequality checks use the source's atanh log intervals with lower and upper endpoints and integer determinants. For s=24,25,26,27 the initial residual slack is respectively about .10379948,.41168862,.71957775,1.02746689. The crucial shift is in the actual ternary endpoint, not an assumption of independence or of uniform least representatives.

Archive connections: [first-hit quadratic physical Farey fence](https://github.com/eliottcassidy2000/math/commit/88754142faa0bd84b26fdd9d31b66eb4679eda0f) also prices a literal additive correction rather than treating real multipliers alone as sufficient; [rational-base Gaussian return law](https://github.com/eliottcassidy2000/math/commit/7ba90d7a4ede32fa52d0a73fcc8b8b1c7562c3d0) distinguishes physical numerator equality from modular coincidence. The present finite exclusions use deterministic CRT bounds and do not transfer those distributional limits.
