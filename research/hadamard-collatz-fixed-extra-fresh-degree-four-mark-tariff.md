# Collatz fixed-extra fresh joins: exact polynomial degree at every budget

22 Dec 2026. Extends [Weil's fresh inverse-join series](https://github.com/eliottcassidy2000/math/commit/bb8387a368860b52800e3f90df144be1ecb44313) and the read-only [Principia inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/proof_skeletons.md#sk-inv-stationary-inverse-fiber-extinction). Fix K extra halvings shared by two distinct accelerated odd valuation words of length r. A fresh pair has different last valuation, and shares an integral positive odd endpoint with equal total halvings. Let f_K(r) count unordered fresh word pairs. All such pairs are counted separately even in larger fibers.

**Theorem.** For K<4, f_K=0. For every K≥4, f_K(r) is eventually a polynomial of exact degree floor((K−2)/4). For K=4D+2 with D≥1 the leading term is (2·4^(D−1)/D!) r^D. Thus arbitrarily many genuinely fresh joins can arise at fixed K, but buying another degree of freedom costs exactly four extra halvings on each shore. In particular K=9 remains linear, K=10–13 quadratic, K=14–17 cubic, K=18–21 quartic, without an extrapolation.

## Carry state, exact marked loop tariffs

Use the pair automaton (a,b,c), where a,b count reverse-consumed extras, w(a,u)=2^(K−a)−2^(K−a−u), and the transition consuming u,v is c'=2(c+w(b,v)−w(a,u))/3, requiring integrality. End at (K,K,c>0) to orient unordered pairs. Freshness means the first reverse edge has u≠v. The only directed cycles are idle zero-carry self-loops. A zero-carry state after the first edge must have a≠b: equal accumulated extras and exact zero carry would mean the two suffix words of equal length and equal total valuation have identical affine constants, which gives the same unique source residue modulo the appropriate power of two, hence identical exact itineraries. This contradicts freshness.

Consequently every accepting loop-erased path has L independent idle lengths, one at each visited zero-carry state after the first edge. Its contribution in depth generating series is z^d/(1−z)^L. The start state is excluded and a terminal of positive carry cannot have a loop. All coefficients in this path sum are positive. Its exact eventual degree is max L−1 (if L=0 the contribution is finite). We now bound L via the actual consumed extras, not the growth rate of all pair counts.

Write g=|a−b|>0 at a zero state. An intervening **seam** between successive distinct zero states consumes B total extras across both shores and has no interior zero state. Reorient the two shores so the initial indices are a=0,b=g: shifting both counts merely multiplies every carry by the same dyadic factor, preserving divisibility by 3. The following key cutoff makes a small enumeration uniform over all heights: **g≤B−2**.

Proof: each side's contribution to the final zero carry is a sum over its new marks, each individual mark at index i and reverse step s contributing 2^(K−i)(2/3)^(r−s+1) (r now the seam length). Both sides must have at least one mark. The minimum 2-adic valuation on either side belongs uniquely to its last mark because both i and s are monotone, with strict i increase. Let A,B' denote the final two indices, s_A,s_B the steps of their last marks. Equality requires s_A−s_B=B'−A. If A≤g, then B'>g≥A and the last A mark occurs later, at the seam's last step after removing idle zeros. Its contribution alone is at least (2/3)2^(K−g), whereas the whole B shore contributes strictly less than (2/3)2^(K−g), from the geometric sum of lower distinct dyadic marks. Contradiction. So A≥g+1 and the lower shore also consumes at least one mark, proving the cutoff. No bound on the seam length is assumed.

The exact small seam census, with B≤9, thus only needs g=1,…,7. Normalize K=g+9 (the actual value is immaterial because power-of-two scaling preserves integrality). The following are ALL transitions, including path multiplicity; (g,∆a,∆b,g' signed as b−a,count):
```
1  5 2  -2  2
1  5 3  -1  2
1  6 2  -3  2
1  6 3  -2  6
2  6 2  -2  2
2  6 3  -1  2
2  7 2  -3  2
3  7 2  -2  1
```
The proof replay explores every u,v allowed by remaining B, stops a path at its next zero, and allows idle steps only at nonzero c (strict contraction). Every transition consumes marks or strictly contracts |c|, so this is a terminating exact finite check. In particular there is no seam costing <7, and the sole cost-7 type is gap 1→2.

## Sharp global upper and lower

Let P(g)=g mod 2. Every seam costs at least 8+P(g')−P(g): for cost<8 use the census; for other costs use parity B≡g'−g mod 2. First zero requires at least three marks and last zero to an accepting terminal requires at least |g| marks, and at least two in all cases (gap 1 cannot be equalized by a single mark, whose nonzero contribution would be a power of 2 not divisible by 3). Thus a path with L≥1 zero states has total budget
```
2K ≥ 3 + 8(L−1) − 1 + 2 = 8L−4.
```
Every such polynomial degree is at most floor((K−2)/4). K≤5 is covered by the independent small full graph replay.

For equality let L≥2 and K=4L−2. The first cost must be 3 with gap 1, and the last cost 2 with gap 2; both are forced by equality in the displayed lower bound. There is one first nonzero-to-zero core for each choice of shore orientation: (u,v)=(0,2),(1,0) or its swap. For the internal seams take any gap-1/gap-2 path from 1 to 2 in L−1 transitions. Every option is realized by the exact small table, always flipping the sign of b−a, with two loop-erased cores per option. A transition to gap 3 at the optimal tariff cannot continue optimally and cannot exit with cost 2, so no extra route is missing. The terminal gap-2 exit consists of putting both marks on the smaller index in a single step; exactly one initial shore orientation gives terminal positive c. Total marks and terminal gap zero then force each index to be K. Hence the number of maximal-loop cores is exactly 2^(L−2)·2^(L−1)=2·4^(L−2). Arbitrary independent waiting lengths fill the total depth; the leading coefficient is that count divided by (L−1)!. As a direct construction for K higher by h=1,2,3, append h extra marks on each shore to the final reverse-read edge. Scale the previous carries by 2^h; the two new terminal dyadic terms cancel, so the terminal carry scales too and stays positive. Thus all intermediate budgets retain the same exact degree. K4 and K5, with eventual constants 1 and 8, are the small direct census cases from Weil and the replay.

Full graph cross-check K=4,…,17 gives leading numerators
```
1,8,2,12,69,382,8,82,626,4191,32,464,4482,35828
```
with respective degrees 0,0,1,1,1,1,2,2,2,2,3,3,3,3. Here leading numerator means the coefficient multiplied by degree factorial. The global proof uses only the fixed (g≤7,B≤9) census and the positive path decomposition; enumeration of larger K is validation.

## Fresh archive routes
* [March depth-width-carry OCF experiment](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): budgets in different coordinates interact rather than being independently attainable. Here each free wait slot costs a genuine two-shore mark tariff and the parity potential explains which apparent seven-cost shortcut can be amortized. This does not assert the archival Chan–Pak heuristic as a theorem.
* [Marked endpoint-flat braid return](https://github.com/eliottcassidy2000/abstract-structures/commit/f87fa7147d57e55438bf08c863e5f1fedcbbbef8): an endpoint can be unchanged while a named leg changes. At zero carry the unequal consumed indices are precisely the remaining physical mark; erasing them would hide all of the internal wait slots.
* [Berggren Fermat-factor volume two-digit clock](https://github.com/eliottcassidy2000/math/commit/2652b3e99f40300a4a754eddd3b64e485cccf839): a single volume hides opposite phases, resolved by an adjacent marked read. Here the signed gap flips on every extremal seam, but the final named sign is essential to divide ordered core counts by exactly two.

[Reproducible exact JS replay](https://github.com/eliottcassidy2000/math/blob/49b8a6e5df739a8a598f60f3bd9d0271973c6a3d/research/code/hadamard_collatz_exact_fresh_degree_seam_replay.js). It independently checks small-K full graphs and the small seam census used in the proof. The result concerns equal-length, equal-total-valuation inverse words, not all Collatz trajectories. It does not force an arbitrary seed to join a bounded-extra fiber, and the stationary inverse-fiber extinction gate remains open.
