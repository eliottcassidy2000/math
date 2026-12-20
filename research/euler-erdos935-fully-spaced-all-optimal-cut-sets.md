# Count all maximizing cut sets for fully spaced confirmation banks

The [finite-horizon optimum](https://github.com/eliottcassidy2000/math/blob/aebe88d9926d8655d11e139a28d3365950461b26/research/erdos935-fully-spaced-finite-horizon-stretch-separation.md) exhibits a maximizer using separated stretches. For k≥2r this separation is **necessary for every maximizer**. Thus the maximizing schedules can be counted, not just priced. Normalize the first probe to time zero and identify a schedule with its consecutive gaps.

Write k=qr+t, 0≤t<r, m=q−1, s=exp(−δ), and Z=L−(k−1)δ. For Z>0:

* If rs<r−1, the tight grid is the unique maximizing gap vector.
* If rs>r−1, there are exactly binom(m+t,m) maximizing gap vectors. Choose any m indices in [r,k−r] with successive differences at least r, and add Z/m to each of those gaps. Use δ at all other gaps.
* If rs=r−1, any separated subset of [r,k−r] may be stretched by arbitrary positive amounts whose sum is ≤Z, including an empty subset. These are all the maximizing gap vectors.

At Z=0 the grid is the only feasible gap vector. A reflection sends one allowed cut set to another; the count above does not identify reflected schedules. The statement remains restricted to physical gaps at least δ.

## Why the previous convexity step is strict

Let a=r−1 and use x_i=exp(−gap_i). For neighboring stretch positions u<v at distance at most a, write the fixed-other-gap score as C+A x_u+B x_v+D x_ux_v. The cited comparison matches negative hull contributions to distinct positive windows, showing A,B≥0. A matched positive term strictly dominates its mate, since the omitted gap factor is <1. Therefore if there is any positive-window monomial containing one of u,v but not the other, the corresponding A or B is strictly positive.

The membership interval of gap i among the positive windows, indexed by their first gap, is

    [max(1,i−a+1), min(i,k−a)].

These intervals are different for any two distinct gap indices when k≥2r: their endpoints are nondecreasing, and a simultaneous plateau would require both i≤a and i≥k−a, which is impossible. Hence at least one of A or B is positive. With x_u x_v=P fixed, A x_u+BP/x_u cannot have an interior maximum: if B>0 it is strictly convex, and otherwise it is a nonconstant linear function. When both gaps are stretched the current x_u is strictly inside [P/s,s]. Thus removing one of the two stretches strictly improves the score. This proves necessary separation without choosing a special maximizer with the fewest stretches.

Once separated, the gain is additive over cuts, as in the finite-horizon calculation. Every boundary stretch strictly hurts: each affected hull is matched to a distinct affected window, with strict gain for a matched window, and an unmatched affected window also gives strict gain. Interior gains have common sign rs−r+1. In the positive case they are strictly increasing and strictly concave in each stretch, so use the whole horizon, split equally, and use the largest possible number m of cuts. Increasing the count strictly improves the optimum by averaging the existing nonzero stretches together with a new zero. In the critical case every allowable interior stretch has exactly zero gain. Finally, subtract (r−1)(i−1) from the i-th ordered cut index. This turns spacings ≥r into strict increasing order on an interval of m+t integers, giving the binomial count.

This is an exact finite-horizon schedule classification in the fully spaced pulse model, not a pointwise Erdős #935 claim.
