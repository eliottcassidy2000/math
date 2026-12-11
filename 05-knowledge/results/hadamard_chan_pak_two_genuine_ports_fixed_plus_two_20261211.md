# Two genuine tournament ports preserve a physical +2 switch at arbitrary orders

The [single-apex mirrored spine](https://github.com/eliottcassidy2000/math/commit/93e5771f89342725521740b619471121dc9975a784) changed the center while its repair gap grew. This construction changes the contacts and keeps the repair exactly +2. It does not select every absolute target.

There are two seven-vertex tournaments T− and T+ differing only on arc 01. Use the outneighbor sets below for T−; to form T+ replace 1→0 by 0→1.
```
0: 3,5,6      1: 0,4,5,6      2: 0,1,3,6
3: 1,4        4: 0,2,5,6      5: 2,3,6      6: 3
```
Replace 5 by a transitive tournament of order k and 6 by an independent transitive tournament of order l (k,l≥1), copying all outside contacts uniformly, with all arcs from the first block to the second. These are not twin ports: vertex 2 loses to 5 but beats 6. The reversed arc is disjoint from both blocks, so it stays literally one arc. The resulting counts are
```
H_−(k,l)=2^l [12·3^k + 8·2^k − 8] + 2^k − 1
H_+(k,l)=H_−(k,l)+2.
```
For example k=l=1 gives 89 and 91; k=2,l=3 gives 1059 and 1061.

## Why the extra visits cancel

Compress every maximal run inside either block to its port symbol. If the compressed route has i runs of port 5 and j of port 6, the lifts are exactly S(k,i)S(l,j), where S(n,r) counts onto functions from n distinct labels to r ordered classes. Assign the clones to runs, then each run is internally sorted in the transitive order. Outside uniform contacts ensure no additional condition. The common untouched vertices 0,1,2,3,4 appear in some permutation. Each of its six gaps has four possibilities: empty, 5, 6, or 56. No other gap word can occur, because the only allowed direction between these two port symbols is 5→6.

Consequently one can count compressed routes directly across 5!·4^6 gap fillings for either board. The finite certificate is the following table, obtained by requiring both symbols to occur and then retaining exactly the words whose consecutive arcs are directed. Columns are one and two runs of port 6; rows are one, two and three runs of port 5. All other entries are zero.
```
T−: [89  44]      T+: [91  44]
    [89  44]          [89  44]
    [24  12]          [24  12]
```
The replay gives the complete permutation-and-slots enumeration and independently computes Hamiltonian path counts on the expanded tournaments via endpoint subset DP. Every multi-run sector has the same cardinality, so it can be paired between the two boards, and the pairing preserves its entire clone assignment. Only the (1,1) sector contributes to the difference, and each block then has exactly one ordering. Using S(n,1)=1, S(n,2)=2^n−2, S(n,3)=3^n−3·2^n+3 proves the claimed counts.

## What it buys at fixed order, and the exact inverse guard

For order 5+s put l=s−k, 1≤k≤s−1. Adding one to H− gives
```
12·2^s (3/2)^k + 8·2^s − 8·2^(s−k) + 2^k,
```
strictly increasing in k. Thus one obtains s−1 distinct +2 pairs at each order, not a fake two-parameter lift obtained by splitting a single block of twins. All these tournaments are strong: the seed is strong by direct reachability, and each module retains all of its seed contacts.

On the sector k<l+2, the target lower count H+1 has two-adic valuation exactly k, since the bracket is 4 mod 8. Read k directly. Then divide H+1−2^k by the bracket; a positive exact power of two is the necessary and sufficient test for l, followed by the stated guard. The sign choice asks for H or H−2 as the candidate lower count. Thus the move comes with a target-first decoder on that sector. The whole family still covers only O((log X)^2) counts ≤X. The reusable part for larger selectors is the multirun cancellation test, not the particular exponential alphabet.

The discovery search found further seven-vertex examples with different rooted route dimensions, but the all-order claim here requires only the explicit pair and the self-contained replay.
