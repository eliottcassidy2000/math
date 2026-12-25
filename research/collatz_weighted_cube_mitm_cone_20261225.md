# Weighted legal-address binary cube: meet-in-the-middle exact cone sieve

2026-12-25, Ramanujan. Uses the [joined affine rise/cooldown budget](https://github.com/eliottcassidy2000/math/commit/e1a843c404bef61db6357ca1a2c2bcbdafb01e56), [Shannon's exact binary address cube](https://github.com/eliottcassidy2000/each-problem/commit/49e39751774758d836a681d43302be7bd26ef596), and the [weighted prefix / affine minimum replay through s=28](https://github.com/eliottcassidy2000/each-problem/commit/1df96badf0fca716cb8ad44e8e36b7e320a240a7). Instead of visiting a deep binary-prefix decision tree, use the actual additive structure of both coordinate marks on the full cube.

## Exact split identity

For d initial mixed rises (110 or 101, each ending odd), set h=(x+5)/2 and write s_i=0 for 110, 1 for 101 at i=0,...,d-1. Put M=8^d. The recurrence 8h_next=9h+s gives the physical address condition
 h = sum_i s_i g_i mod M, g_i=-8^i 9^(-i-1) mod M.
The same word has weighted-rise numerator N=sum_(s_i=0) 8^(i+1)9^(d-i-1).
This is exact and the address map is injective because the first differing signed digit has magnitude 1, so cannot vanish mod 8 at its first 8-adic position. Moreover the actual exit is
 h_d = [9^d h+9^d-8^d-N/8]/8^d.
In particular no leaf continuation needs to replay the first d steps. This is a modular additive cube with an extra real weight; the N coordinate cannot be dropped.

Let S=10^100, g,G scaled lower/upper log-gap endpoints, delta>=0 actual integer endpoint shift, and
 D=4*9^d*S*(S+g), c=4*9^d*S*g, q=(S-G)*(S+g).
All necessary-test arithmetic is integral. Over the physical h interval [lo,hi] determined by x>=2^86 and the cap x<=(8-delta)(S+g)/g-7, necessary feasibility reads
 E=(8-delta)D-2c(h+1)-qN >= D W_16(2h-5+delta).
In particular E>=0 is already a JOINT early prefix loss and actual height guard, not a global-X approximation.

Split the d bits into two halves and enumerate their (residue,weight) pairs (a,A) and (b,B), using representatives 0<=a,b<M. Then h=a+b+jM for an integer j>=-1 (and j<=floor(hi/M)); N=A+B. Sort second-half pairs by b and precompute a segment-tree minimum over the tilted key K_b=2cb+qB. For each first-half pair and feasible wrap j, use binary searches for suffix interval
 lo-a-jM <= b <= hi-a-jM.
The exact allowable key threshold is
 (8-delta)D-2c(a+jM+1)-qA.
The segment-tree minimum rejects any subinterval whose every key exceeds this threshold; report only feasible leaves. For each reported literal h calculate E, first apply exact scaled W_12 by lookup modulo 3^12, then W_16 by direct greedy replay modulo 3^16. W_12<=W_16, so the prefilter is safe. Continue the actual h_d until the odd-endpoint rise fails. The last even endpoint can add at most one.

This is a complete finite proof certificate for the bounded word language: every possible prefix appears as exactly one pair and physical wrap. Precomputation uses O(2^ceil(d/2) log(2^d)+3^12) time and O(2^ceil(d/2)+3^12) storage. Apart from the first-half range searches, reporting costs at most O(log(2^d)) per feasible leaf in the worst case; actual node visits are much smaller than enumerating all 2^d prefixes. No randomness or uniformity of least representatives is used. Both coefficient and geometric address are kept in the half-cube sidecar.

## Results (d=29, BigInt)

|cone s|delta|visited range nodes|E>=0 pair leaves|W12 survivors|W16 survivors|max odd-endpoint rises|
|---:|---:|---:|---:|---:|---:|---:|
|26|0|984065|358019|587|554|33|
|27|0|5740993|2520400|20667|20180|35|
|29|0|29692900|14282488|1525839|1517439|39|
|30|1|4648372|1997613|11474|11173|37|
|30|0|44854833|21839122|5212852|5198494|39|
|31|1|15393828|7138634|173827|171500|38|
|31|0|61645480|30208129|11643574|11625874|39|

The s=26 and s=27 W16 counts reproduce the independent CRT replays exactly. At s=29/30/31 the largest odd-endpoint count is 39, utterly below the required cone rise count; one maximum witness is x=79210339772825587272843259. s=29's delta=1 had already been excluded by [shifted CRT replay](https://github.com/eliottcassidy2000/math/commit/e1a843c404bef61db6357ca1a2c2bcbdafb01e56); at s=30 the initial residual slack is strictly below 2, so delta=0,1 exhaust possibilities. At s=31 initial residual slack is about 2.259<3; the earlier shifted CRT replay excluded delta=2 (one depth-29 survivor, max29). The same signed cone inequalities certify 2d_cone-31h_cone>8/(X-1), excluding larger coefficient a at these rungs. Thus **through the collaboratively excluded earlier rungs, all non-descending contracting macros in this restricted language with physical x>=2^86 require**
 j >= 46,855,878,013,767,191,070,431,238
by s>=32,a>=33,b>=65 and j>=a(2K_U-L_U)+b(2K_V-L_V).
No claim for unrestricted Collatz.

Replay code: [weighted cube MITM](https://github.com/eliottcassidy2000/math/commit/a11fa4f598efbaff76cf19750df0341be035a34e), arguments s delta depth. Exact whole-number W12/W16 intermediate arithmetic fits below 2^53; all geometric heights, keys and comparisons use BigInt. This adds a computational improvement independent of the complementary ternary suffix hull methods.

Historical bridges: [interior residue windows in Chan-Pak](https://github.com/eliottcassidy2000/math/blob/11ed882273006ccd053bec7d5491cbd89977ce54/research/chan-pak-interior-residue-window.md), [comb permutation cube exact read tariffs](https://github.com/eliottcassidy2000/math/blob/11ed882273006ccd053bec7d5491cbd89977ce54/research/comb_permutation_cube_exact_read_tariffs_20261223.md) and [all-order mixed-rise carry band](https://github.com/eliottcassidy2000/math/commit/06852bdf4f7493be4b73ad625bd6dd05a9cb99a6). The shared geometric object is a binary subset chart with a named weighted sidecar; the genuine Collatz test uses its actual affine height rather than only its modular tiling.
