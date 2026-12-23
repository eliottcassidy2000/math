# Lossless hyperplane address budget on two-chain Ferrers grids

Read 000217 [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound/tex/intro.tex) and [mathematical idea](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound/tex/idea.tex). This extends Shannon's [exact width slicing theorem](https://github.com/eliottcassidy2000/math/commit/4ff42867c2a79c3dac307cfef5e2542b67e633a5) in a different direction: lossless vertex addresses, not just adjacent cover moves.

For disjoint chains of lengths a-1,b-1, the embedded order ideals are a grid of a*b points (i,j), using prefix indicator coordinates on both chains. A real affine hyperplane restricted to that grid reads sign(u(i)+v(j)-c), where u and v can be arbitrary real functions: take consecutive differences as the physical coefficients. Equivalently a binary sign matrix is achievable iff its column 1-sets form a chain under inclusion (equivalently, no alternating 2x2). Necessity follows by sorting u; sufficiency by choosing a common row ordering so every column is a prefix, then a column-specific threshold. No vertex lies on the plane if half-integer thresholds are used.

Let S(a,b) be the minimum number of such sign matrices separating every grid point. Information lower bound ceil(log2(ab)) is immediate. Independent chain addresses give upper ceil(log2 a)+ceil(log2 b), but they need not be optimal.

## Exact remainder multiplication

Suppose a-by-b grid has a lossless k-bit Ferrers bank, leaving r=2^k-ab unused binary words. Another a-by-c bank uses l bits, leaving s=2^l-ac unused words. Then an a-by-(2^l b+r c) grid has a lossless (k+l)-bit bank with EXACTLY rs unused words.

Construction:
1. For each original column j, make 2^l copies, one for each constant suffix of length l. Each point gets its old k-bit prefix and the suffix identifying the copy.
2. For each of the r unused prefix words create c more columns. That prefix is constant across all a rows, and suffixes are obtained from the second bank.
The two families of used words are disjoint and injective. For every old bit, all extra columns are constant down the rows, compatible with its existing row-order threshold. For every suffix bit all first-family columns are constant down rows, compatible with the second bank's row ordering. Hence every coordinate is still one physical affine hyperplane. The exact unused mass is the Cartesian product of the unused prefix and unused suffix sets. This argument is not just a counting estimate: it preserves Ferrers signs at each recursive step.

## Exact all-length consequences

For a=3, begin at k=2 with one column and three distinct two-bit words, leaving one hole. Append two bits with the same three-row one-column bank. Each step replaces b by 4b+1, preserving exactly one unused word. Thus at even k, b=(2^k-1)/3 is attained. At odd k append one suffix bit constant on rows, doubling b, leaving exactly two unused words. For every b, choose the needed k=ceil(log2(3b)) and delete unused columns if necessary. Hence
  S(3,b)=ceil(log2(3b)) for every b>=1.

The same proof works for every a=2^d-1: d-bit one-column bank leaves one hole, append d bits repeatedly, then append s<d bits constant on rows to multiply columns by 2^s (the remaining 2^s<a for a>1). The case a=1 is trivial.
It also yields a=5: transpose the 3-by-5 four-bit optimal bank to get 5-by-3 with one hole. The three-bit one-column bank leaves three holes. Appending a four-bit bank with one hole preserves any remainder; powers of two appended to the four-bit bank cover k=4,5,6 and length-three seed handles k=3. Repeat four-bit extensions to cover all k>=3. Therefore S(5,b)=ceil(log2(5b)) for every b. Powers of two are trivial via separate addresses.

More generally, for any fixed a, a one-hole bank permits an exact recurrence on any existing optimal bank by appending that one-hole bank. A classification of every a with one-hole bank remains open here.

## Explicit 3-by-5 microcosm (15 out of 16)

Use prefix words 00,10,11 on the three rows, with 01 missing. Four columns carry the four constant suffix words; the fifth column has prefix 01 for every row and suffix words 00,10,11 respectively. This creates all length-four words except 0101. Per-coordinate row orders are inherited from the three ordered base words, and the special column or common suffix just contributes an all-zero/all-one column on the other bits. Thus 4 hyperplanes are enough, versus 5 for independent 3-state and 5-state chain addresses.

With nonnegative physical normals each sign is monotone along a maximal chain of a+b-1 states, changing at most once, so S_monotone(a,b)>=a+b-2. The individual prefix coordinate cuts achieve equality. For the width-two ideal grids, just two planes suffice for strict adjacent-move detection (one pair of alternating prefix signs), but a lossless state address costs at least ceil(log2(ab)); at 3-by-5 the three budgets are 2,4,6. This distinguishes detecting a change, retaining all information, and enforcing monotone geometry.

## Independent finite check

Enumerated possible Ferrers masks for the 3-by-5 case and searched using balanced split capacities. 1470 masks satisfy the necessary per-bit population bound 7 or 8. The search found a four-plane bank independently of the constructive remainder recurrence, e.g. four masks with rows:
11100/11100/10000
10000/10010/11110
00000/01101/11101
01010/11011/01000.
Each has nested row/column sets after suitable row permutation, and all 15 four-bit point labels are distinct. The explicit analytic construction above is simpler.

Archive joins: [Ferrers width slicing](https://github.com/eliottcassidy2000/math/commit/4ff42867c2a79c3dac307cfef5e2542b67e633a5), [ordered Haar row tariffs](https://github.com/eliottcassidy2000/math/commit/0ac3f5a36732f07e43dd25f023a336ad7cb26047), [signed bridge-slice transport](https://github.com/eliottcassidy2000/math/commit/2e76aff5a0ecd50d5badd42b61f811fcad57711c). This is a named finite grid-address construction, not a solution of the general cube slicing or Collatz conjectures.
