# CRT-cube folds force a rank gap before the width gap

Generalize the [two cyclic packet result](https://github.com/eliottcassidy2000/math/blob/b49d9d3895a66ff51850ef7f52ed056cb939b493/research/two-cyclic-smith-packets-exact-rank-width.md). Let a_1,…,a_d>1 be pairwise coprime, P=∏a_i, and read the exponent multiset reduced modulo each period P/a_i. Width is the diameter of the combined support in Z; rank counts exponents with multiplicity on each side.

* At ranks n<2^(d−1), the first collision width is **P**.
* Below width P every rank-2^(d−1) collision is exactly an alternating 2×⋯×2 CRT box. The first width at that rank is found by a circular gap of such a box. When Σ_i 1/a_i≤1/2 it is exactly **Σ_i P/a_i**.
* Without a rank restriction the very first width is **P−∏_i(a_i−1)**, the degree of the monic polynomial lcm of the packet relations. At this width the minimum rank is exactly its positive coefficient mass.

In particular for axes (2,3,5) the complete rank/width sequence is: ranks 1–3 first collide at 30, ranks 4–5 at 23, and ranks ≥6 at 22. For (3,5,7), the rank-four width is 71, although the first polynomial relation already fits at width 57 and has positive mass 13.

## Line sums and the minimal boxes

If the diameter is <P, all occupied integer sites are distinct modulo P. Identify residues with the CRT product of the d axes. The integer difference of the two exponent multisets has zero sum on every axis-parallel line: that is exactly the folded packet equality. Slice at the last coordinate. Each nonzero slice has zero line sums along the other axes. There must be at least two nonzero slices because the sum of the slices is pointwise zero. Induction from d=1 gives total absolute mass at least 2^d. At equality there are exactly two slices and they are negatives of each other, each an equality pattern by induction. This is a signed unit checkerboard on a 2×⋯×2 box. Positive mass is therefore 2^(d−1); when total rank equals that bound no common padding survives. At width P, a pair of integers separated by P already collides at rank one, and can be padded to any rank.

A CRT box can be translated to have one vertex zero. Its axis increments are t_i P/a_i for 1≤t_i<a_i, with each direction chosen independently. For this box, take the shortest arc containing its 2^d residues in the cyclic order: its width is P minus the largest successive circular gap. Minimizing that number over the increment tuples gives the exact minimal-width box. If Σ_i P/a_i≤P/2, the all-small-positive increments attain width Σ_i P/a_i. Conversely, in a putative shorter lift, every edge is shorter than P/2 and hence has the unique signed representative of its residue difference. Each axis then has a fixed signed incremental step throughout the box, of absolute value at least P/a_i. Its total span is the sum of those absolute values, a contradiction.

## Polynomial width and examples

A signed difference polynomial, shifted to nonnegative exponents, folds to zero precisely if each x^(P/a_i)−1 divides it. The roots of the monic lcm among the P-th roots are precisely the roots indexed by an integer divisible by at least one a_i. There are P−∏(a_i−1) of them, and all are simple. At equality in the degree bound any relation is a nonzero integer multiple of that monic polynomial, so no smaller rank can realize the first degree. The coefficient sum is zero since 1 is a root.

For (2,3,5) the lcm is, up to overall sign,
```
(1−x^6)(1−x^10)(1−x^15)(1−x) / ((1−x²)(1−x³)(1−x^5)).
```
It has degree 22 and positive mass 6. To check the next width, enumerate t=(1,t_2,t_3) with t_2=1,2 and t_3=1,…,4, form the eight subset sums of (15,10t_2,6t_3) mod 30 and take the largest gap. The best gap is 7, giving width 23, with sides (0,3,5,8) and (15,18,20,23). Thus ranks 4 and 5 cannot achieve the degree-22 polynomial collision and can both use the width-23 checkerboard. On (3,5,7) the same enumeration has largest attainable gap 34; the minimal box uses increments (35,21,15). The degree-57 lcm has positive mass 13.

This concerns finite spectra made of exponent multisets, not a realization of every such multiset in a named Project 11 quotient. The checkerboard is an exact higher-dimensional analogue of the two-packet rectangle.
