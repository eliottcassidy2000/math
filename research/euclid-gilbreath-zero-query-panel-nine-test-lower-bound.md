# A nine-test lower bound for the exact zero-query seed at optimal height

The [coarse row-110 certificate](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md) works without any gap magnitude reads, and 1,223 is the least possible largest test prime. At that ceiling **at least nine distinct tests** are necessary even on just the two-edit subfamily. This does not assert that nine suffice for the full coarse problem.

Here are explicit witnesses. An entry (i,j,e) changes normalized half-gap i by e and half-gap j by −e, using zero-based raw indexing from prime 3. Between those gaps the proposed prime positions translate by 2e. The table lists all prime factors of composites among those translated positions, restricted to primes ≤1223, and a changed row-110 cell (address, old value, new value).

| i | j | e | Rejection list ≤1223 | Changed cell |
|---:|---:|---:|---|---|
| 149684 | 149685 | -2 | 3 | 149625, 1, 3 |
| 141721 | 141722 | 2 | 5 | 141706, 2, 0 |
| 149680 | 149681 | 2 | 13 | 149577, 0, 2 |
| 149677 | 149679 | -2 | 17, 101, 1171 | 149625, 1, 5 |
| 149683 | 149684 | 2 | 47, 179, 239 | 149625, 1, 5 |
| 149685 | 149687 | 2 | 67, 317 | 149625, 1, 3 |
| 149678 | 149680 | -2 | 71 | 149577, 0, 2 |
| 202315 | 202317 | -2 | 761 | 202235, 0, 2 |
| 224658 | 224659 | -2 | 1223 | 224611, 1, 5 |

These nine rejection lists are pairwise disjoint. A panel confined to the ceiling must hit every list or admit the corresponding false word. In particular **3, 5, 13, 71, 761 and 1223** are individually forced at that ceiling. This is a lower bound for arbitrary panels with that ceiling, not just a greedy deletion test within a published panel. Without the ceiling, dropping the row with list beginning at 17 leaves eight completely disjoint unrestricted rejection lists and hence an eight-test lower bound.

To replay, sieve the odd-prime prefix through 3,681,151. At each witness check membership of both edited raw values in their original four-wide parity bands (1 and 2 are fixed), and trial-divide each translated interior position. A candidate equal to the divisor itself is not rejected. Evaluate 110 absolute-difference rows on the named output cell's 111-gap cone, before and after the displayed changes. The start, endpoint, and every other candidate position are unchanged; the reported new apex is enough to refute exact seed equality. The two-edit witnesses do not bound how many tests higher-order departures might require.

## Stronger cardinality bound at the ceiling

The disjoint-list argument forces the test at 3. [Lagrange's complete two-edit optimization conditional on retaining 3](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md) shows that a nine-prime exact-row panel for that subfamily has largest test at least 1409. Hence **at least ten primes are required at the optimal ceiling 1223**, for the unrestricted coarse seed target as well. This uses only necessary conditions; it does not certify a ten-prime panel at that ceiling.

## Unconditional sharp 9/10 frontier

Replace the witness at (149677,149679) by the one at **(141716,141717,+2)**. Its two true half-gaps (60,5) become (62,3), and its only translated prime position is 1,895,483 = 17·43·2593. The row-110 cell at address 141706 changes from 2 to 0. Regenerate this case from [Lagrange's replay](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md). This replacement's complete rejection list {17,43,2593} is disjoint from all eight retained complete rejection lists, even with no bound on the primes. Consequently **nine tests are necessary unconditionally**. With a nine-test panel whose ceiling is less than 1409, the first witness forces 3; Lagrange's conditional optimum for two-edit exact-row witnesses then rules out that panel. Thus any nine-test panel needs largest test at least 1409.

[Shannon's complete decision-diagram certificate](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) gives matching nine- and ten-test upper panels at 1409 and 1223. Together these prove the unconditional Pareto frontier for cardinality and largest modulus: **(9,1409)** and **(10,1223)**. No assumption that the panel retains 3 or 5 is needed. The arithmetic witnesses and the upper certificates concern the fixed finite prefix only.
