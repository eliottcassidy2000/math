# The two highest positive carry layers have exact parity pools

The [one-negative midpoint result](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) and [simultaneous invisible-toggle theorem](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) distinguish the effect of a fixed sign from the all-positive reference. At that positive reference, the two highest nonzero carry layers have the following exact structure, even when all eligible gates are toggled simultaneously.

Let P=2^d, H=P/2, d≥3. A gate with v₂ of its unsigned downstream binomial equal to k contributes the mask z^i(1+z)^u at bit k+1 (divide its coefficient difference by 2^(k+1) and reduce mod 2). Higher-valuation gates have zero response in that digit. The simultaneous theorem applies at precision k+2.

* **k=d−1:** the reachable space is the direct sum of the H−1 adjacent-pair bits on {1,2}, {3,4}, …, {P−3,P−2}.
* **k=d−2:** the reachable space consists of the even masks on each of exactly two pools, `A={1,…,H−2,H}` and `B={H−1,H+1,…,P−2}`. The rank is P−4. Relative to the even-total interior there is exactly one extra obstruction; its cut straddles the center, rather than separating the odd and even indices.

There are no larger carry layers in the all-positive transport. These are arithmetic of frozen signs, not assertions about actual prime differences.

## Maximal layer

Use Kummer carries via subtraction of i from the binary complement n=P−1−u; equivalently they are the carries of adding i+u in the d low bits. Because i+u≤P−1 there is no final carry, so a maximal gate carries at all positions 0 through d−2. In particular u and i are odd. Its mask is a union of disjoint adjacent odd-even pairs by separating the low bit of the submask of u. No outer index participates.

Write u=2v+1 and i=2w+1. For every w from 0 to H/2−1, take v=H/2−1−w. This makes i+u=H, has u,i odd and complementary higher low bits, and carries at every position below the top; its pair-index support consists of w+b with b a submask of v. Ordering by w gives a triangular spanning family for the left half of the pair indices including the central pair. Reflecting gives the right half, with the same central pair at the join. Thus all H−1 pairs are independent and attainable.

## Penultimate layer: upper obstruction

There is exactly one missing carry below the top. We prove the mask has even weight on A; its total weight is even, which also proves B parity.

1. If u≥H, then n<H and the mask is the union of translates a distance H apart of z^i(1+z)^(u−H). Because an interior carry is required, u−H>0 and 0<i<H−1−(u−H), so each half is even and neither of the exchanged center indices H−1,H is used.
2. If u<H and the carry into the top bit is absent, then in the lower d−1 bits the sum of i and u is <H. All mask indices lie in one half (according to the high bit of i). The boundary H−1 or H of that half could occur only at equality of the low sum with H−1, or at zero incoming i respectively, both of which force no carries. Hence the whole even mask belongs to one pool.
3. Otherwise u,i<H and the top incoming carry is present. If u is even, the low carry is missing, and deleting that bit leaves the maximal layer at width H. Its doubled adjacent-pair supports, in either index parity, stay within the two pools. If u and i are odd, the mask consists of odd-even pairs, and the only such pair split by A is {H−1,H}. That pair occurs iff H−i is a submask of u. Since i is odd, the high bits of H−i complement those of i, so this would propagate the low carry all the way through—impossible in the penultimate layer.
4. If u is odd and i is even, the only missing carry is at bit zero and every higher low bit carries. The mask consists of even-odd pairs. Its A parity is the sum of the coefficients at H−2 and H (the two split pairs). Write v=floor(u/2), w=i/2 and h=H/2. The two membership tests are whether h−1−w and h−w are submasks of v. The low bits of v,w are both one since the first shifted bit starts a carry. The two tested numbers differ only in their low bit, which is available in v. Thus both tests agree and cancel.

## Penultimate layer: attaining both pools

Lift every maximal width-H gate into the low and high halves with u unchanged and i shifted by zero or H. The lower bits carry maximally at width H but no new carry above, so this produces every adjacent pair within each half's interior. Also double u and double i or double i plus one. These lifts add a missing low carry and produce every distance-two pair obtained by doubling the maximal width-H pairs, in both index parities. The adjacency and distance-two families connect A and B separately: inside each half the distance-two edges join consecutive adjacent-pair blocks; the central distance-two edges {H−2,H} and {H−1,H+1} attach the exchanged points. Graph edges of a connected pool generate its even masks. This proves attainment rather than just an annihilator bound.

## All intermediate positive layers

For every (2\le k\le d-3) the span is the **entire even interior**, of rank P−3. Together with Euler's [one-carry Hamming-slice result](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md) and the two upper layers above, this classifies every nontrivial positive carry layer.

At the base width d=k+3, doubling the penultimate width-H masks yields four connected even pools, two even-index and two odd-index, with points 1 and P−2 still absent. Let S=P/8=2^k. The two u=1 gates at i=S−1 and i=5S−1 have exactly k trailing-one carries and join the corresponding even and odd pools separately on each side. The joined left pool is `[2,H−3] ∪ {H,H+1}`; only a join across the two resulting pools is still needed. Use the following actual gates:
* d=5: (3,H−5), four consecutive support positions, three in the left pool.
* d=6: (7,H−9), eight consecutive support positions, seven in the left pool.
* d≥7: (9,H−7), support {H−7,H−6,H+1,H+2}, three in the left pool. The carries are at bit zero and consecutively at bits 3 through d−2, giving k exactly.

For the first two gates direct binary addition gives k carries. Taking (u,i)=(2^k−1,1) then attaches source 1 with all its other support in the connected interior; reflect to attach P−2. This gate carries exactly k times when adding its u and i. To pass from larger widths H to P at fixed k, doubling the established full width-H space gives the even-index and odd-index interiors independently. The u=1 gate at i=2^k−1 joins them, and the same two endpoint gates finish. This proves the whole middle range without needing a special negative sign.

For example at P=16, the two upper quotient ranks are 7 and 12, compared with the one-carry all-positive Hamming-slice rank 11. The same gate geometry has different quotients at different carry depths. A gate count or a parity-only CA replay cannot distinguish them.
