# Ye–Zhang: exact read budgets when a factor pair is not yet localized

## What transfers from the paper

[Ye–Zhang, author manuscript and source](https://github.com/xuda-ye-math/Polynomial-Integer-Factor), §§2–8, starts by naming the Hensel blocks. A rational factor is a union of blocks. The marked logarithmic-derivative column is equal to the derivative on its own local component and zero on the others. True unions give small integer polynomials; a base-B lattice makes short vectors expose their bounded modular residual without losing the marked frame. The first random projection pins a bounded lift; the second tests it at degree-weighted precision without choosing another lift after seeing the test. The algorithm accepts only after exact recombination/certification. The coefficient-height term is nearly input-linear in the two-projection theorem; the published Prism experiment is on a different, single-projection implementation, not validation by timing of the second theorem. Integer content is not factored.

The following exact read model isolates one small part of this: what a binary union test can reveal before the support of the lone bad block is known. It is not a polynomial factoring speedup and charges one query regardless of the cost of implementing it. It complements the [known-pivot cut model](https://github.com/eliottcassidy2000/math/blob/36651d89ff806535b661883ee7e803caf13e613a/research/shannon-polynomial-projection-pivot-cut-reconstruction.md), which starts after the blocks have been named.

## The hidden pair theorem

There are n=2^k named sites. Exactly one pair forms a block; every other site is a singleton. A query is any subset and returns whether it is a union of blocks. Equivalently, invert the reply and read whether that subset splits the pair. The task is to identify the pair.

For k≥3 the worst-case adaptive minimum is 2k−1 and the fixed minimum is 2k. At k=2 both minima are 3; at k=1 both are zero.

**Adaptive upper bound.** Give sites all k-bit labels. Check the coordinate cuts until the first split at j. There is now one endpoint on each side of that cut and their first j−1 coordinates agree. Using subsets entirely within the first shore, read its endpoint's other k−1 bits. Using subsets within the second shore, read its endpoint's k−j later bits. A subset supported on one shore reads exactly one endpoint. Total j+(k−1)+(k−j)=2k−1. The decision tree with that many levels is optimal by ceil(log2 binom(n,2)).

**Fixed upper bound.** The report is the XOR of the two fixed columns. Label sites by x in the field of 2^k elements, and use the 2k coordinates of (x,x³). The report determines s=x+y≠0 and x³+y³. Their combination (x³+y³+s³)/s is xy. The two roots of Z²+sZ+xy are exactly the unordered pair.

**Fixed lower bound.** Suppose 2k−1 tests suffice. Their columns form a set S in the elementary binary group of size n²/2; pair sums are distinct and the columns themselves must be distinct (two equal labels would alias their pairs with any third label). Sums of three distinct columns lie outside S. Any triples with the same sum are disjoint, as canceling a shared element gives a forbidden pair collision. Hence
`binom(n,3) ≤ (n²/2−n) floor(n/3)`.
If k is odd, n≡2 mod 3 and this fails. If k is even, n≡1 mod 3 and equality is forced. For each z outside S its (n−1)/3 triples leave one site a(z) uncovered. The number of triples is odd, so XORing all the sites gives a(z)=z+XOR(S). This injects the complement into S, which is impossible for n>4. At n=4 use the three columns of the identity together with the zero column.

## Archive transfers and next question

- K4 XOR microcosm: the first table has six possible hidden partner edges and 3 bits are enough in both models. At eight sites, five adaptive vs six fixed is the first strict gap. Equal report counts are not the same as realizable XOR edge labels.
- Nine-clock partner register: a named shore is usable once its split is detected; before that, guessing which pair survives loses essential information. Here the first split turns the same observation operator into a named-endpoint reader.
- Gilbreath parity versus marked boundary: on a known support the report is a single parity; the extra issue is locating the support. The failure of the fixed bank at even k is a global compatibility constraint (all outside labels would need near-perfect complementary triple packings), not an individual low-rank test.
- Compare the signed marked height charts: roster identities must survive both the cheap projection and the precision escalation. Counting reports gives the right adaptive budget but ignores which reports can share one static frame.

The next sharply defined variant is two hidden pairs. Here the bit for a single subset is their OR, not their XOR, so neither the cubic bank nor the lower-bound triple packing transfers verbatim. A reusable refinement must preserve which tests split exactly one pair, not just whether a global sum vanishes.
