# Exact inert Pollock peak and exponential tail rate

In the [inert norm collision model](euler-pollock-inert-norm-collision-moments.md) let p be odd and 2 mod 3, and put C=1−p^−2. At precision k the exact peak of the observed density is 1+Ck, attained at every unit shared sum h and discrepancy v=0. Moreover
```
lim_(u→∞) u^(-1) log sup_k Pr_uniform[D_k(h,v)≥u] = −log(p)/C.
```
The probability here is over the uniform target grid, not over produced representations.

A nonzero center of valuation t contributes at most C to the density after the average over centers: the proportion (1−1/p)p^−t, the scaling p^t and the maximal norm density 1+1/p multiply to C. The zero center contributes at most 1. For v=0 and h a unit the forced norm 19a²−8ha+h² is always a unit. If a is divisible by p this is immediate. In general it is a quadratic in a/h with discriminant −12, a nonsquare at inert p; the leading coefficient 19 is a unit. Thus every center layer attains C and the zero layer adds 1.

For a nonzero discrepancy, centers of valuation higher than v_p(v) cannot contribute, and the zero center cannot contribute at all. Combining with the peak, uniformly
```
D_k(h,v) ≤ 1+C(1+min(k,v_p(v))).
```
This gives an upper tail exp(−u log(p)/C+O_p(1)). To get the same rate below, choose k≥m, put h among units and v≡0 mod p^m. For every t<m the forced norm differs from the above unit by a multiple of p, so the first m center strata each still contributes C. This event has target measure (1−1/p)p^−m. Taking m=ceil(u/C) proves the lower exponential bound with the same leading constant. No Bernays or height estimate is needed, and this does not imply a global target density.
