# Sharp named-wheel inverse on a heredity-restricted family

Extend [Heraclitus’s named inverse](https://github.com/eliottcassidy2000/math/blob/3d284ec7fa26259acce3b03319a7de5b7833d0bb/research/heraclitus-gilbreath-pooled-wheel-inverse-condition-number.md). Suppose early survivor laws are supported on a **downset** D of named subsets (every subset of an allowed state is also allowed). The sharp total-variation amplification is not in general the unrestricted constant with the board size replaced by the largest allowed state. It also remembers **how far apart the largest allowed states can be**.

Let h≥1 be the maximum size in D. Let X=exp(T), where T is the sum of independent exponentials of means b_p, the per-hole hit probabilities in the later wheel. Assume h b_p<1. Write L_j=E[(2X−1)^j]. If there are two or more h-sets in D, let s be the minimum size of their pairwise intersections. Then the sharp inverse constant is
     
    max{ (L_h + L_(h−1))/2, L_h − E[(X−1)^(h−s)(2X−1)^s] }.
     
If D has only one h-set, omit the second term. The result concerns arbitrary mixtures supported on D, not a claim that a specified constrained early CRT wheel realizes every mixture on D.

## Derivation

The late transition preserves the downset: only holes are removed. Boolean inversion stays within D because each interval [B,A] for allowed A is wholly present. In the inverse column for output atom A, the coefficient at B⊆A is E[X^|B|(1−X)^(|A|−|B|)]. Its sign is alternating by cardinality, and the column's L1 mass is L_|A|.

On mass-zero vectors the sharp TV operator norm is half the largest L1 distance of two inverse columns. For unequal sizes it is bounded by (L_h+L_(h−1))/2, attained by an h-set and one of its (h−1)-subsets: overlapping entries have opposite signs. Pairs tied at a size <h have norm at most L_(h−1). For two h-sets, entries agree at every common subset, so half the distance is L_h minus the absolute mass on their common subsets. Summing over subsets of their s-point intersection gives E[(X−1)^(h−s)(2X−1)^s]. This is nondecreasing in the intersection size, pointwise in X. The extremizing difference of output atoms lifts to a mass-zero input direction; perturb a strictly positive early distribution by a sufficiently small multiple of this direction to see sharpness for probability laws.

## A strict separation at one wheel prime

Use one later draw with b=1/10 (for example p=11 with one protected mark and span less than 11). A nested downset with a unique allowed two-hole maximum has inverse constant **25/18**. A downset consisting of subsets of either of two disjoint pairs has the same maximum size h=2 but inverse constant **55/36**. Both follow from E X=10/9 and E X²=5/4. The second price is larger: the largest-set contrast competes with the adjacent-size contrast and wins.

If only the total count is retained, the same nested count chain is available for either downset, and its sharp inverse constant for recovering the early **size distribution** is 25/18 in both cases. Indeed the size projection of inverse column j keeps the sign on each bin and thus its L1 mass L_j; the two top adjacent bins give the unrestricted mass-zero norm. The named/pooled discrepancy follows from the restriction geometry, not a changed survival rate.

## Older archive transfers

- [Singer difference downsets](https://github.com/eliottcassidy2000/math/commit/06467aa556e3270795b289265225fd047afcc759): hereditary closure is the operation that retains every interval needed for inversion.
- [Weighted Pascal extinction on digit downsets](https://github.com/eliottcassidy2000/math/commit/07899faf63486d7cb0aac6da90e51db5f7e1840a): keep the support restriction while transferring the weighted operator, rather than substituting a maximum rank.
- [The March tournament cycle deletion identity](https://github.com/eliottcassidy2000/math/commit/585c9680564093d004602ae485d273096413d8b9): an overlap cancellation can replace an exhaustive comparison. Here the surviving correction is a sum on the common subsets of two top states.
