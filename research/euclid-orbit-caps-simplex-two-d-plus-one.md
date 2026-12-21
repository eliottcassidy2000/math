# A 2d+1-cap simplex on literal doubling orbits

The [two global coloring reads](https://github.com/eliottcassidy2000/math/blob/bec129d5cd7428b54d7042724f76f25d92647bd6/research/euclid-orbit-caps-two-global-registers-for-tournament-colorings.md) can force singleton blocks without any separate collision cap. This improves the general [3d−1 signed-star bound](https://github.com/eliottcassidy2000/math/blob/fe94af4115598eeab0a6cc4552113bb982874146/research/nemenyi-arithmetic-tensor-simplex-3d-minus-one-star-bank.md) for d>=4. It uses a larger odd clock; the [six-cap d=3 construction](https://github.com/eliottcassidy2000/abstract-structures/blob/744074b7952dd7a576f8dbaaaa618a8cb9d646d9/concepts/hidden-mixed-direction/sparse-doubling-caps-force-a-full-simplex.md) remains better for d=3.

For d>=3, mass m>=d+1, and any odd n>40m³, take d axis caps, d−1 directed leaf-to-root caps, and two global caps. Name the root coordinate x0, let t=d−1, and take A=m. The two forms are A*x0±sum_(i>0) x_i, with rescaled deficit budgets Q_-+1/2 and Q_++1/2 respectively, where
```
Q_± = m(A²+t)−(A±t)².
```
The non-point-mass survivors are exactly the translates and common inversions of (m−d)δ0+Σ_i δ_(e_i).

The axis and directed checks are unchanged from the prior proof. Normalize an active root at +1. Every positive active leaf is elsewhere; every negative active leaf is on the root atom. If r>=1 leaves are negative, the minus form has quadratic deficit at least (m−1)(A+r)². Subtracting Q_- and using r>=1 gives at least
```
2A(m−1−t)+(m−1)−t(m−t)>0
```
since A=m and m−t>=2. Thus the minus form excludes negatives. If k<t positive leaves remain, the plus form has quadratic deficit at least m(A²+k)−(A+k)². Its excess over Q_+ is (t−k)(2A+t+k−m)>0. Hence all leaves are positive and active. Now their occupancies c_i away from the root sum to t, and the minus deficit is m(A²+Σc_i²)−(A−t)². It fits iff Σc_i²<=t, forcing each positive occupancy to be one. This final step folds collision detection into the same minus cap.

For the true Fourier deficit, Taylor's remainder after dividing by (2pi/n)² has total absolute size <=binom(m,2)(2pi/n)²(A+t)^4/12 <1/4 using n>40m³ and t<m. The half-integral cutoff therefore gives exactly the integer quadratic comparison. All good magnitudes are positive. The two full-support forms are in different doubling orbits since carrying all leaf coefficients to their negatives would also negate A, and 2A is nonzero modulo n. The axes and leaf-root forms have smaller distinct supports. Both concentrated and simplex survivors are attained; majority normalization in every coordinate recovers the center, so there are 2n^d nonconcentrated survivors.

This does not prove the minimum number of caps, nor realizes a prime-gap occupancy register.

## Linear clock size by exact trigonometric comparisons

The same bank in fact works for **odd n>4(m+d−1)**, hence for every odd n>=8m−7. Use the *exact* simplex deficits as thresholds, not their quadratic proxies. Put A=m and t=d−1. Every relevant distance is at most A+t, so lambda is strictly convex on the entire real interval of lifted differences and strictly increasing in their nonnegative magnitudes.

With a negative leaf the minus projection has root A+r, r>=1, and every other position is nonpositive. The cost from the root alone is at least (m−1)lambda(A+1). The correct minus target is (m−t−1)lambda(A)+t lambda(A+1)+(m−t−1)t lambda(1). The lower bound exceeds this by (m−t−1)[lambda(A+1)−lambda(A)−t lambda(1)]>0. Indeed the ratio of the first difference to lambda(1) is sin((2A+1)pi/n)/sin(pi/n), at least 2(2A+1)/pi by the chord bound. This is >t. Thus no negative signs remain.

If only k positive leaves are active, the plus cost is minimized when the k marks lie on distinct atoms. A merge replaces two positive occupancies a,b by a+b,0: all other terms weakly increase by convexity (including the root's term), while their mutual distance grows from |a−b| to a+b and strictly increases its contribution. Under distinct placement the plus cost is D(k)=(m−k−1)lambda(A)+(m−k−1)k lambda(1)+k lambda(A−1). Hence D(k−1)−D(k)=lambda(A)−lambda(A−1)−(m−2k)lambda(1)>0 for 1<=k<=t, since its first-difference ratio is at least 2(2A−1)/pi>m−2. Any k<t therefore fails the plus target. Finally with all t positive leaves active, the same strict merge argument under the minus form (now the original occupancies are negative) rejects every repeated atom. The exact distinguished simplex passes by definition. The doubling-orbit and positivity checks above are unchanged. This improves the sufficient clock size, not the cap count already established independently at large size by [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/880fa5ae4ca4f2f704951eab5038f1fbc9df34ac/concepts/hidden-mixed-direction/simplex-triangle-bank-and-two-global-caps.md).
