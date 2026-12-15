# Closed staircase and equality cases for projective moment erasures

The [projective moment hierarchy](https://github.com/eliottcassidy2000/math/blob/4877587742153e5067f3f1fc180703c489e1c175/research/scalar-angular-projective-moments-exact-erasure-hierarchy.md) expresses the maximum number of retained points hiding k independent projective matrix fields as an optimization over span dimension and component count. It collapses to a three-step rule, with only one exceptional tie of extremal shapes.

Let r≥2 be the vector dimension over F_q, write k=ra+b with 0≤b<r and 1≤k≤r²−1, and put d=r−a, N_i=(q^i−1)/(q−1). The maximal size of an observed set still hiding k fields is
```
b=0:             N_d
b=1 and d≥2:     N_(d−1)+1
otherwise:       N_(d−1).
```
The minimum erased count is N_r minus this size. Equality shapes respectively are a full d-dimensional vector subspace projectivized; a full (d−1)-dimensional vector subspace projectivized together with one outside point; and a full (d−1)-dimensional vector subspace projectivized. A zero-dimensional subspace has empty projectivization. The sole extra shape is at q=2, d=3, b=2: three independent points tie with the three collinear points in the third case. These shapes classify actual survivor sets, not just achievable cardinalities.

## Proof

For a retained span of vector dimension e and c independent eigenvalue components, the hidden dimension is r(r−e)+c−1 by the original observer theorem. If e>d, even using c=e gives at e=d+1 at most ra−a < ra+b=k; the strict inequality uses k>0 (and when d=r there is no larger e). At smaller e≤d−1, the largest possible survivor set is the full projectivization at e=d−1, with hidden dimension r(a+1)≥k. At e=d, one needs c≥b+1, which is possible only if b+1≤d. The maximal cardinality at this rank is N_(d−b)+b: a single large component of dimension d−b and b singleton components. This follows by strict convexity of N_i on positive integers, and the displayed optimizers must be fully filled; additional components strictly lose size.

For b=0 or b=1 the rank-d option wins whenever available. For b≥2 and b+1≤d, the difference between N_(d−1) and N_(d−b) is the sum q^(d−b)+⋯+q^(d−2), at least 2(b−1)≥b. Equality requires b=2 and q^(d−b)=2, i.e. q=2,d=3. This proves the closed formula, together with the equality cases from the component optimizer. In the tie case any noncollinear triple spans the three one-dimensional components, while any collinear triple is a whole binary projective line.

This concerns the projective matrix-field observer. Its actual identification with the raw scalar angular moments was established in rank three and reciprocal degree one, not in every rank. The same distinction between dimension and where it occurs is visible in the [angular pair-carry tree](https://github.com/eliottcassidy2000/abstract-structures/blob/bb81142444f757a092133eaa1565db8847ee2b95/translations/absolute-shtuka/angular-pair-carries-decode-projective-tree.md).
