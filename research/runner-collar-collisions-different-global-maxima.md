# Identical exact runner collars can hide different global maxima

This sharpens the [exact collar collision](https://github.com/eliottcassidy2000/math/blob/6a4c685e9901c7c0a4550a154ecf2ebd915a5a3e/research/lonely-runner-all-order-collar-invisible-interior-speeds.md) from a different physical phase to a different global maximum, with an exact gap independent of the fast nominal speed. The base is {1}; the marked collar centers are j/q, for any fixed odd q≥3.

Fix any bounded relation coefficient budget D≥1. Choose K with 2qK>D, let a=2qK, b=q(2K+1), and choose the common extreme offset h to be a multiple of 2q(b+2) with h>Db+D. For arbitrarily large M≡1 mod 2(b+2), use
```
V={1,M,M+a,M+h},       U={1,M,M+b,M+h}.
```
For M>D(b+h)+D the entire named relation box is identical (both contain only the zero relation). Both t families have exactly the same safe-set membership in every compact j/q collar at sufficiently large M, uniformly over clearance thresholds bounded away from zero. Yet their global best clearances are exactly
```
max_t c_V(t) = 1/2,
max_t c_U(t) = (b+1)/(2(b+2)).
```
The gap is 1/[2(b+2)]. Taking q divisible by a fixed odd modulus also makes their corresponding speeds match modulo that modulus. No even modulus is claimed.

## Identical local reads

An integer relation with coefficients bounded by D first forces the three fast coefficients to sum to zero by dominance of M, then forces the coefficient of h to be zero, then the interior-fast coefficient to be zero by a>D. All other coefficients are then zero. At t=j/q+x/M the offsets contribute hx/M, ax/M or bx/M after removing the fixed integers hj/q,aj/q,bj/q. On every bounded x-range, the two outside phases are closer to each other than the gap 2rho between consecutive safe intervals once M is sufficiently large, uniformly for rho≥rho_0>0. If the extremes are safe they share an interval, and either interior lies between them. This proves pointwise membership equality, not just asymptotic equality.

## Sharp global separation

Every speed of V is odd, so t=1/2 attains the absolute upper bound 1/2. For U, by reflection take t in [0,1/2], and let delta=1/2−t. If delta≥1/(2b), runner 1 alone gives clearance at most 1/2−1/(2b), below the stated maximum. Otherwise the circular distance between the phases of M and M+b is ||bt||=1/2−b delta. If both phases have clearance at least rho, they belong to a common safe arc of length 1−2rho, implying rho≤1/4+b delta/2. Together with the constraint from runner 1, the best possible bound is the intersection of 1/2−delta and 1/4+b delta/2, at delta=1/[2(b+2)].

Write t*=(b+1)/(2(b+2)). Since b is odd, (b+2)t* is an integer. The congruences on M and h give {Mt*}={(M+h)t*}=t*. Also {bt*}=1/(b+2), so {(M+b)t*}=1−t*. All four speeds achieve clearance t*, proving sharpness. In particular the maxima lie by a center omitted by the j/q collars; there is no conflict with equality inside the collars.

Example: q=3, D=5, K=2, h=102, M=1021 gives V={1,1021,1033,1123}, U={1,1021,1036,1123}, with maxima 1/2 and 8/17 exactly. This is a four-speed information obstruction, not a claim near the minimal Lonely Runner threshold.