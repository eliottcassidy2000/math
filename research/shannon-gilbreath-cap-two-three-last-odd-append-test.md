# Deepest odd column entry controls the no-hole test at caps two and three

[Littlewood's partial-column certificate](https://github.com/eliottcassidy2000/math/blob/1ce0ae708a491a135ae47ae9de2bc758a729dd03/research/littlewood-gilbreath-full-append-interval-through-30-million.md) shows how a binary tail can pay for a hot head. Here is a complementary exact test when the **whole input prefix** is already capped at two or three. It concerns the right fringe of a finite nonnegative integer difference triangle, not a bound on prime gaps.

For a prefix of length n under the map (D x)_i=|x_(i+1)−x_i|, let c_j be the rightmost entry in row j, 0≤j<n. The known append criterion says there are no holes throughout [0,1+Σc_j] iff c_j≤1+Σ_(i>j)c_i for every j.

## Pascal inversion at the deepest odd entry

In any row of length m, its own right-fringe parity vector determines the entire parity row: the k-th fringe parity is the XOR sum with binomial coefficients mod 2 of the last k+1 row parities. The coefficient at the newly included left endpoint is 1, so this is triangular. If the fringe parity vector is (1,0,…,0), the row is therefore all odd, because the constant-one row has exactly this vector. If the vector is all zero, the row is all even.

Take L to be the last index with c_L odd, if any. The row at L consequently consists entirely of odd entries. If L does not exist, the entire input row is even. A column all of whose entries are zero comes only from an all-zero prefix: induct on the length using that the rightmost entries of rows 0 and 1 are zero, and apply the same zero-column assertion to the row of differences. Then all differences are zero, and the original row is constant zero.

## Cap two

If L exists, row L is all ones and all deeper rows are zero. The last nonzero c is 1, which pays for every earlier entry capped at 2. If L does not exist, every entry of c is even; its last nonzero, if any, creates a hole. Therefore a prefix in {0,1,2} has the full interval **iff it contains a 1 or is entirely zero**. In fact binary Pascal inversion computes the stopping row L exactly from the input parity word, and the next row is zero without computing any high bits.

## Cap three

If L exists, row L consists of ones and threes. If it is mixed, its next row is a nonzero even row; the final nonzero entry is even, so there is a hole. If row L is all threes the last nonzero fringe entry is 3, also giving a hole. If row L is all ones, the final nonzero is 1; the only additional test is that the immediately preceding nonzero fringe entry, if present, is at most 2. With that test met, every other entry has at least two units in its suffix, paying for any value at most 3. The all-even case is unchanged: no holes iff the input is all zero.

Thus at cap three the parity word determines *where* to test, but a uniform check on row L and one named fringe value determine *whether* it passes. One cannot replace the row check by its rightmost entry: (3,1) and (1,1) have the same parity word and c_L=1, but the first has a residual 2 and the second does not. Uniformity alone is not enough either: (2,3) has an all-one last odd row, but the earlier fringe 3 creates a hole.

The structural operation is the Pascal/Rule 90 doubling table used as a locator, followed by integer tests only on the named row and fringe. Like the marked Zeckendorf separator it identifies which high bits matter; like a marked tournament deletion it distinguishes a named boundary from an anonymous count. The sum cap for the true next gap is still a separate requirement, and a cap-two or cap-three prefix is not the unrestricted prime half-gap array.

## Arbitrary cap: exact separation of row uniformity and column debt

The parity argument does not actually require a small cap. For any nonzero nonnegative integer prefix, a hole-free interval forces the row at the last odd fringe index L to be identically 1. If L does not exist, the last nonzero fringe value is even. If the all-odd row at L is not constant, its next row is nonzero and even; all subsequent rows are even and the last nonzero fringe value is again even. If it is constant with value larger than 1, the fringe ends at that value. Conversely, if it is identically 1, all remaining tests are on the fringe above L. Keep the running suffix sum there, ignoring zeros, until it reaches H−1 for input cap H; all earlier entries automatically fit. Thus at most H−1 nonzero fringe entries need their own inequality checked, and the first is the terminator 1. This bound counts tested nonzero entries, not the cost of finding them.

The parity stage can be computed without forming the difference triangle. Reverse the input parity word to p, pad it with zeros to length a power of two, and apply the binary subset-zeta transform. Its output at k is the XOR of p_i over i submasks of k, which is exactly the k-th fringe parity by the expansion of (1+z)^k in characteristic two. Looping over bit positions and XORing into slots having that bit computes all fringe parities in O(n log n) binary operations. The actual arithmetic row at L still needs to be supplied or computed.

A finite replay agreed for all 25,123 words of lengths one through seven across caps two and three. No parity-only claim is made above cap two.
