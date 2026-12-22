# Sharp transition-split recovery from two cut quadrants

[Euler's separable-minimum compiler](https://github.com/eliottcassidy2000/math/blob/c4101db5a91d47aa382050a732c5f9b44eb8d304/research/euler-gilbreath-mixed-cut-separable-minimum-compiler.md) counts failed banks without duplicating neutral cut witnesses, provided the transition split is unique. His earlier [row graph criterion](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/euler-gilbreath-mixed-rung-row-recovery-and-alias-bound.md) recovers that split when δ>3q. A two-cut argument sharpens the uniqueness range to δ>2q, and equality can genuinely fail.

Use u=T−1 odd≥5, δ=K−d, M=K−T, d≥2u, q=δ−(2u−3), s=M−2δ. A candidate at the degree-optimal bill buys R=M−δ=δ+s neutral contacts in every ordinary row. For a mixed cut of k|l ordinary transitions (k even≥2 on the ground side, l odd≥3 opposite), put q_l=δ−(k+1)(l−1)−1≤q. Each failing cut pays at most q_l+s crossings outside the fixed transition block.

## A second split must pay for at least three quadrants

Suppose two failing cuts have genuinely different ordinary transition partitions, always marking the ground side as the first side. Each ordinary row now has a two-bit type recording its shores at the two cuts. There are at least three nonempty types: fewer would mean either one cut has an empty ordinary shore, the splits agree, or the splits are complements. The last is impossible since each ground-side ordinary count is even and u is odd.

Split the neutral sites into their four corresponding quadrants. Let z_a be the size of each quadrant. For any row of type a, it can buy at most z_a contacts free in both cuts, so its two-cut crossing cost is at least R−z_a. Choose one distinct row of each of any three nonempty types. Their combined crossing cost is at least 3R−M=δ+2s, since those three quadrants are disjoint. But the whole two-cut budget is at most q_l+q_(l')+2s. Therefore
```
δ ≤ q_l+q_(l') ≤ 2q.
```
If all four row types occur, the same argument using four rows gives 4R−M=2δ+3s≤q_l+q_(l')+2s, or 2δ+s≤q_l+q_(l'). Thus the four-type alias is more costly than a three-type alias.

Consequently **δ>2q implies unique transition split** for every bank with a mixed failure, even if it fails some isolating tests. The separable-minimum compiler can therefore subtract per-split counts without overlap throughout this larger band; the older sharp endpoint-diameter argument likewise needs only uniqueness, so carries over. This is a uniqueness certificate, not a claim that the simple 4q Hamming graph still decodes the split throughout the larger band. One can find the split by testing the consecutive odd transition blocks.

## A sharp equality example at 41 marks

Take u=7, T=8, δ=22, q=11, M=33, K=41, d=19 and ground extras b=5. Label ordinary rows 1,…,7. Partition the neutrals into X,Y,Z, 11 each. Use cyclic order
```
g, X, 1,2,3, Y, 4,5,6, Z, 7.
```
Rows 1,2,3 buy exactly Y, rows 4,5,6 buy exactly Z, and row 7 buys exactly X. Ground buys one lift at each of five distinct X sites. All transition–transition contacts are present with their required multiplicities. This is a degree-optimal candidate.

The two opposite shores (1,2,3,Y) and (4,5,6,Z) are genuine cyclic intervals, with disjoint named transition blocks. Neither has any bought neutral crossing. Each transition block contributes (4+2)3=18<19, so both fail. All isolating tests pass: sites in Y,Z have three ordinary contacts; X has one ordinary contact, but its only ordinary neighbor in the purchased graph is row 7, and neither adjacent neutral gap of row 7 contains X. Ground's increments on X are 1−m≥0 because each of its contacted sites has one lift. Every other isolating increment is nonnegative. Direct enumeration confirms minimum isolating cut 19 and exactly two failing mixed cuts, both weight 18 with different transition splits. This proves that the strict constant 2 in the uniform uniqueness condition cannot be improved.

Three archive operations: [the shared 56-state Pell address](https://github.com/eliottcassidy2000/math/commit/620c27929ee902fe355287ad7da7a5915aabfd71) suggests retaining the simultaneous type of a row rather than its separate relaxed memberships; [prime-layer necklace cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggest enforcing the common mark by comparing entire partitions; [the dyadic marked clock's extra glued rank](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) suggests looking for a latent direction even when the individual read budgets are saturated. These are transfer mechanisms, not a proof for actual prime gaps.
