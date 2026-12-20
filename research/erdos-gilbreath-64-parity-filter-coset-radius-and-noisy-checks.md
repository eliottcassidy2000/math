# Exact repair geometry of the cap-six 64-parity filter

In [Weil's height-two necessary test](https://github.com/eliottcassidy2000/math/blob/3e99e73a75ff3c15759906194b205ce0774c0735/research/weil-gilbreath-cap-six-height-two-exact-thirteen-parity-checks.md), the 64 half-gap parity bits are folded by XOR of their four 16-bit quarters. The allowed folds repeat an even four-bit word four times. This note measures that **binary parity filter**, not height two on the prime array itself.

The 64-bit legal code has covering radius exactly **8**. The counts of its 8,192 cosets by distance to the code are
```
distance   0   1    2    3     4     5     6    7    8
cosets     1  16  120  560  1613  2656  2200  864  162
```
Every farthest word has exactly **8·4^8** nearest repairs in the 64 raw bits. In addition, with arbitrary linear parity reports, **18** nonadaptive reports are necessary and sufficient to test acceptance even when one report can be wrong.

## Repair formula

In the fold put positions of each residue mod four in a lane, and write n_i for its count of ones, from 0 to 4. A constant target q_i=0 costs n_i flips in that lane, while q_i=1 costs 4−n_i. A flipped folded bit is realized by changing one of its four supporting raw bits; disjoint folded bits use disjoint supports. Thus the minimum Hamming cost in the original 64 bits is also the minimum folded cost.

Start from the lane-wise cheaper choices, of cost s=Σ min(n_i,4−n_i). If some n_i=2, its tie permits even total parity at no cost. If none ties, use s when the chosen q has even parity, or add min_i |4−2 n_i| when its parity is odd. This is optimal since changing parity needs an odd number of changes to the preferred lanes and every change has nonnegative cost. With no tie the cost is at most six (if any n_i is 1 or 3), or at most four (if none is). With a tie the cost is s≤8, with equality iff every n_i=2. There are accordingly 6^4 folds at maximal distance and eight allowed targets for each, all at distance eight. Every changed folded bit has four independent raw-bit choices, giving the repair count. The fold is surjective, so each of the eight folds in one folded coset names exactly the same 64-bit coset.

For the table, enumerate the 5^4 ordered count tuples, weight each by ∏ binom(4,n_i), use the cost formula, and divide by eight. An independent scan over all 65,536 folds and their eight targets gives the same counts. This proves exact distances in the abstract filter and does not assert that changing one half-gap parity yields another prime block.

## The dual weight enumerator and one wrong report

A raw dual word is constant on each four-position folding fiber. On the four folded entries in each lane the selected bits must have even parity in **all four lanes**, or odd parity in **all four lanes**, because the allowed target q ranges over all even four-bit words. The dual weight enumerator is therefore
```
(1+6 t^8+t^16)^4 + (4 t^4+4 t^12)^4.
```
The minimum weight is eight, with exactly 24 minimum checks, sharpening the isolated-read uniformity observation. The summand with all four odd lanes is the additional condition beyond the twelve within-lane checks.

For robustness, let R be the linear map of an arbitrary fixed bank of m reports. To distinguish legal words from illegal words with one wrong report, every difference outside the legal code must have reported weight at least three. In particular the kernel of R is contained in the legal code. Take a 13-dimensional linear complement of the legal code: it injects as a binary linear length-m code of minimum distance at least three. The disjoint radius-one balls give 2^13(m+1)≤2^m, so m≥18. Conversely encode the 13 ordinary syndrome bits in a length-18, dimension-13 code whose parity-check matrix has the 18 distinct nonzero five-bit columns numbered 1 through 18. The matrix has rank five and no zero or repeated columns, hence minimum distance at least three. The resulting 18 linear reports distinguish the zero syndrome from every nonzero one even with a wrong report. Reports here are arbitrary precomputed XORs, not individual rank reads; the actual odd-prime and height-two tests still have to be done separately.
