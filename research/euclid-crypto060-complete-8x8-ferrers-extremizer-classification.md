# Complete classification of every 20-edit 8×8 Ferrers board, by exact rank

Rotation 86/223 (060). Source inspiration only: a collection of checks may reveal more structure than its maximum alone. No quantum decoding or cryptographic analysis.

We strengthen the earlier [exact 8×8 maximum20 proof](https://github.com/eliottcassidy2000/math/blob/5d373e27e3ababa14bb91cb1db71fa0bc7872d0b/research/euclid-erdos151-exact-eight-by-eight-ferrers-tariff.md) and our subsequent [rank2/3 result](euclid-crypto059-rank-three-ferrers-64-square-threshold.md). Earlier proof reduced potential 21-edit boards only. Here we classify **ALL** 20-edit matrices, including every unbalanced degree profile.

**Theorem.** Every binary 8×8 board of Ferrers edit distance20 is doubly balanced (each row and column weight4). Under separate row/column permutations there are exactly THREE such boards. Their binary ranks are4,5,6 respectively, each self-transpose up to row/column permutations.
| rank | canonical row masks (hex) | locally doubly sorted representatives |
|---:|---|---:|
|4|0f 33 55 69 96 aa cc f0|1|
|5|0f 33 55 69 96 aa d8 e4|10|
|6|0f 33 55 6a 96 a9 d8 e4|4|

Therefore the exact-rank 4,5,6 maxima are each20; rank7 maximum exactly19; rank8 currently bracket18–19 (the subcase with row and column profiles (3,4,4,4,4,4,4,5) is excluded at19 by a full-rank prefix-pruned census of193835 nodes and zero leaves). Exact rank≤3 already 0,0,16,18. The rank7 witness row masks [14,92,106,113,147,165,184,198] have rank7, differ by one cell from a rank6 optimum and therefore distance≥19; the classification rules out20. Rank8 witness [14,94,106,113,147,165,184,198] has rank8 and exact18 by direct all40320 orders.

## Complete finite pruning proof
For every row ordering π, cost is sum over columns r−max prefix of ±1 walk, r=column weight. Mean over all permutations depends only on weight. For weights0..4 the exact means are 0,7/8,47/28,131/56,187/70 and symmetric for 5..8. Hence any board with minimum≥20 must have both row and column sorted degree profiles in the following 21 multisets (global complement included):
23444444, 24444444, 24444445, 33334444, 33344444, 33344445, 33444444, 33444445, 33444455, 34444444, 34444445, 34444446, 34444455, 34444555, 44444444, 44444445, 44444446, 44444455, 44444456, 44444555, 44445555
Only 55 ordered pairs have equal total. This is exact necessary condition since if mean<20 some actual row order has cost<20. Use transpose for row profile.

Within each matched profile, order rows by nondecreasing weight, columns likewise. Among permutations inside equal-weight groups choose lexicographically smallest row-major bit string. It must be sorted within each equal-weight row group (or a row swap reduces it); likewise within equal-weight column group, columns sorted lexicographically by down-column bit strings (swap decreases first differing cell). We can therefore enumerate all candidate boards obeying both local sorted requirements; some are multiple representatives of same global orbit, harmless.

**Crucial strong pruning:** for ANY named ordered prefix of k rows, k=2,3,4, the conditional expected full cost over uniform orders of remaining rows must be≥20. It is additive across columns, depending only on total column weight and its prefix bits. Precompute exact integer table
  T[k,r,b]=840 · average_{w: popcount(w)=r, low_k(w)=b} [r−max prefix ±1 (w)].
The denominator divides840 for k=2,3,4. Impossible prefix entries (no completion) may be set0 because such choices cannot reach any valid final board. For each candidate new row, check every subset of 2,3,4 known rows containing it and ALL their orders as potential full-order prefixes. Reject whenever the table sum<16800. All tested quantities integers, so no probabilistic assumption.

Replay pseudocode, enough to reproduce:
```
P = sorted length8 weight profiles with mean >=20 (use rational means)
for each col profile b in P:
  for row profile a in P with same total:
    DFS ordered rows, initial zero column counts and histories.
    At depth d choose 8-bit mask of weight a[d].
    if same row-weight as previous require its lex bit string >=previous.
    For each column j require current count <= b[j] <= count+remaining.
    Within equal-weight adjacent columns whose histories agree,
       require current left bit <= right bit.
    For each subset of size k=2,3,4 ending with new row,
       evaluate all k! ordered prefixes using T, reject if any sum<16800.
    At complete row set collect leaf.
For each leaf: evaluate all40320 row orders, exact min.
Keep those with min>=20.
For each winner and all40320 column permutations:
   permute bits, sort row masks; take minimum lex hex row word.
```
DFS nodes including root calls: **739,758**. Only **139** leaves; ALL have balanced row and column profiles 44444444. Among leaves rank4:7, rank5:44, rank6:72, rank7:16. Exact 40320-order minima leave just 15 local-sort winners (1 rank4,10 rank5,4 rank6). Canonical row/column quotient yields the three table representatives; transposing each and recanonicalizing returns itself. This is exhaustive over all 21×profile possibilities, not restricted constant-weight candidate codes.
Independent earlier 3240-code census gave marked winners rank4:24,rank5:288,rank6:144 (456 total); this agrees with the new global classification. Additionally tested all 29,184 one-cell changes of those winners: none remains20 (all possible rank3/less by prior theorem not20).

## Archive and peer roots
- [March relative permutation averaging](https://github.com/eliottcassidy2000/math/commit/dad92633c6bc1fe6e2501a5c9802a6ad3dbc7ea0): conditioning on short prefixes converts average into an exact extremum exclusion.
- [Integral Bier ballot basis](https://github.com/eliottcassidy2000/math/commit/7c853198155ea2dfda772eecd8b24880eca435e2): explicit binary threshold cost as ballot prefix maximum.
- [March tiling-square codec](https://github.com/eliottcassidy2000/math/commit/d60aac1532e1557c88edaf49f6dcbb42a16d067f): actual 64-cell tiling addresses rather than only an overall count.
- Peer [Hardy two-sector receiver dictionary](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92) and [Neményi all-width five-row tariff](https://github.com/eliottcassidy2000/math/commit/244147b225e3f76cc4944e5b18232c5d293effd9). This is an exact local signed Ferrers edit classification, not the distributed Erdős #151 conjecture.

The user's 64-cell bracket now has three explicit optimal shapes, all self-transpose, and exact rank restrictions. Rank8 remaining 18–19 should not be presented as closed until an exhaustive threshold19 exclusion or genuine19 witness.
