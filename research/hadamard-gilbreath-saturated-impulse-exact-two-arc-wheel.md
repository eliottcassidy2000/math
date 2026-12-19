# The exact two-arc wheel for a saturated Gilbreath impulse

Extend [Littlewood’s all-depth mod-3 gate](https://github.com/eliottcassidy2000/math/blob/51a5f2d7f73fb1d7c6b7715fe5cc361c96b64acf/research/littlewood-gilbreath-minimum-range-one-prime-impulse.md). At Mersenne depth L−1, L a power of two, a full run of L entries of height q (initial range q, 3∤q) requires exactly two constant half-gap arms of length L−1 and one central exceptional gap a+e, e=±q. Thus the 2L prime offsets are 2(ia+e·1_{i≥L}), i=0,…,2L−1.

For an odd p≤L, admissibility forces p|a, and then two residue classes suffice. For p>2L admissibility is automatic. For L<p≤2L with p∤a, divide offsets by 2a. The resulting two cyclic arcs of length L start at 0 and s=L+e/a mod p, with 0≤s<p. They cover the circle exactly if p−L≤s≤L: the first reaches the second if s≤L, the second reaches back to the first if p−s≤L. In all cases the exact number of permissible start phases is max(0,s−L)+max(0,p−s−L). If p|a, only one or two residues are occupied.

This gives the whole prime-wheel condition, not just the primorial floor. Among residues a modulo any p in (L,2L], precisely 2(p−L) work if p∤e and only the zero residue works if p|e. In the first case s runs bijectively over all residues except L as a runs over the nonzero ones; the admissible s count is 2(p−L)−1, and a=0 adds one. Multiply the relative fractions by CRT among a already divisible by the product of the odd primes ≤L. The two signs have equal density but can have drastically different least a.

## Exact first candidates at q=2

L | least half-gap a for e=−2 | least half-gap a for e=+2
--|--|--
4 | 3 | 15
8 | 630 | 105
16 | 375375 | 1276275
32 | 5615693723640 | 23966978570535
64 | 734225267309887638355270200 | 1061401207111953383913101865

These are first admissible *offset words*, not first prime realizations. To replay, for each L compute B as the odd primorial through L, then test a=Bk in order with the given two-arc rule. The first k pairs (negative, positive) are (1,5), (6,1), (25,85), (56,239), and (12520,18099). Exhausting all smaller k proves minimality in the stated model. For an actual block of primes above 2L the same minima are necessary. Existence and consecutiveness do not follow from the wheel.
