# All circular orders: sharp pure-erasure two-batch asymptotic

The [eight-run arc adversary](https://github.com/eliottcassidy2000/math/blob/7b33cf958a07a17b2962f8a5e073c2624cf339df/research/gilbreath-eight-run-pooled-two-batch-erasure-law.md) and balanced diametric openings match in their *leading term at every fixed circular order*. Let 2r bands alternate, use repeated circular interval reports in two batches, and allow s marked erasures and no lies. Put D=s+1. Define
```
F_r(x) = r x + max( r(1−r x)_+,
                    max_(1≤u<r) ceil(u/2)(1−u x)_+ ).
```
The exact optimum differs from D min_(x≥0) F_r(x) by at most O(r²), uniformly in D. In particular this computes the unrestricted leading coefficient for every r; it is not confined to a repeated-semicircle opening.

**Lower bound.** If the first batch has t reports, either erase it all or keep an arc of u+1 bands. Averaging over all arcs shows that some such arc has at most floor(ut/r) opening reports nonconstant on it, because a report has only two boundaries. Erase those reports and answer the remainder consistently on the arc. The exact no-feedback separation budget on that arc is ceil(u/2) times the remaining distance; this is the paired-boundary matching law, including an exterior dummy if u is odd. The all-erased case uses r times the remaining distance. If an indicated erasure requirement exceeds s, its positive-part term is zero (the spent cost t is enough as a lower bound). Thus every first-batch size costs at least D F_r(t/(rD)).

**Upper bound.** Use the r diametric cuts in counts differing by at most one. If every cut type was erased, all survivors can be handled by a fixed circular matching. Otherwise, if u types are unknown, the survivors are contiguous with at most u+1 bands. To see this, the known semicircles intersect inside one known half, where each further known half clips one end or does nothing. Each distinct internal boundary has unknown type and these types do not repeat inside that half. At least u floor(t/r) erasures were spent, so the remaining budget is at most ceil(u/2)(D−u floor(t/r)). Types assigned zero probes count as unknown. This yields the same envelope except for O(r²) from rounding the per-type counts; round the minimizing t to an integer, which costs at most another O(r²) by the Lipschitz bound on the affine pieces. No feedback within either batch is used.

**Ten-run example.** For r=5, write the normalized total using y=t/D. The competing bounds are 5−4y for all erased, 1+4y/5 for an adjacent pair, and 2−y/5 for four retained bands, plus terms dominated by these and the spent cost y. The increasing adjacent-pair and decreasing four-run bounds cross at y=1, with value 9/5. The all-erased bound crosses the four-run bound earlier at y=15/19 and 35/19, but both of those pieces are decreasing there, so that crossing is not optimal. Moreover with D a multiple of five, take exactly  t=D, evenly distributed across the five diametric types. There is no rounding loss and the exact cost is then 9D/5. Thus the exact asymptotic coefficient is 9/5, not the pair/all-erased value 5/3 or the repeated-semicircle value 13/5. For r=3 and 4 the envelope yields 3/2 and 8/5 respectively; their integer corrections lie beyond the asymptotic statement.

This is a finite model for returned-bit erasures, not a bound for the infinite prime-gap wall.

## Exact ten-run rounding for every D≥15

Write D=5q+j with 0≤j≤4. The continuous lower bound gives ceil(9D/5)=9q+2j. In the opening, use q copies of each of the five diametric cuts (t=5q). The cost bounds for zero surviving types and for u=1,2,3,4 missing types are respectively 5q+5j, 9q+j, 8q+j, 9q+2j, 7q+2j; with no missing types the cost is just t. Thus whenever 3j≤4q, the upper bound is exactly the lower bound. In particular **every D≥15** has exact integer cost ceil(9D/5), not only D in the zero residue class. No claim is made here for all smaller D.
