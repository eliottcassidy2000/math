# Exact self-similar near-maximum entropy law and stability (174)

Manifest only: 000174-random-3cnf-hard-for-res-parity, tree 4efe798d1defaa5b521aa90e4945d4b50e61f34f. Independent fractal math, continuing [172](https://github.com/eliottcassidy2000/math/commit/66344b768ad025f56ee98ffa4a796ca67bc062a8) and the finite boundary census [173](https://github.com/eliottcassidy2000/math/commit/1670e83eee7e1c888a36fcfcce7a53e15bd8af97).

Write S_d for the generalized Takagi tree entropy, M_d its max, and D_d(t)=M_d-S_d(t). Let K_d be its maximum set: one point for odd d, two-map Cantor set for even d. The entropy deficit is quantitatively equivalent to distance from its rigid or fractal maximum set:
    D_d(t)=Theta_d(dist(t,K_d)).
Moreover the near-maximum volume is EXACTLY self-similar below a positive cutoff, with exponent 1-dim(K_d), not just a box-dimension estimate.

## Functional recursion on allowed cylinders
For odd d, let b=d, r=1 and C be the closed central digit cylinder [m/d,(m+1)/d]. The local entropy bound is saturated throughout C; subtracting the max identity from S_d's recursion gives
    D_d(t)=b^-1 D_d(bt mod1), t in C.
Its maximum point lies strictly inside C.

For even d, let b=d², r=2, and C be the two closed pair cylinders with digits (m-1,m),(m,m-1). The two-term deficit from 172 is zero on each of these closed pair cylinders. More explicitly it is
 (B-L_d(dt))/d+(B-L_d(d²t))/d²-c/(2d);
it is everywhere nonnegative, and equals zero on C. Thus
    D_d(t)=b^-1 D_d(bt mod1), t in C.
The infinite maximum set is precisely the attractor of these r cylinders. It stays a positive distance from every first-level cylinder boundary, and is symmetric about 1/2. C may include a touching boundary in the binary case but the interior attractor still has gaps.

For a point not in K_d, iterate until the first exit from C, say after n accepted blocks. Let y be the exiting point. By continuity and compactness of the closure of the complement of C, disjoint from K_d, the exit deficit D_d(y) lies between positive constants (depending only on d) and a finite upper constant. The exact recursion gives D_d(t)=b^-n D_d(y).

The geometric distance also scales exactly by b^-n when t lies in its accepted cylinder: all cylinders of a fixed depth have equal lengths and disjoint interiors, and K_d's copies lie symmetrically away from the two endpoints. Any copy in a neighboring cylinder is no closer than a point in the local copy (compare the leftmost or rightmost local point to the nearest external endpoint with the same relative margin). Inside its cylinder the affine map is a similarity to [0,1]. Thus dist(t,K_d)=b^-n dist(y,K_d). Since exiting points stay a positive fixed distance from K_d, the claimed two-sided stability follows. This is a local linear stability law even though S_d itself has fractal global regularity.

## Exact rare near-maximum tail
Let F(eps)=Leb{t in [0,1]:D_d(t)<=eps}. The complement of C has deficit at least delta_d>0. For every 0<eps<delta_d, near-maximal points must lie in the r allowed cylinders. Each contributes exactly b^-1 F(b eps) by the affine recursion. Hence
     F(eps)=(r/b) F(b eps).
It follows that F(eps)=eps^alpha G(log_b eps) for all sufficiently small eps, where alpha=1-log_b r=1-dim K_d and G is a bounded positive, period-one function of log_b eps. We do not assert that G is nonconstant. Positivity follows from continuity at a maximum and the fixed finite base scale; boundedness follows from F<=1 on that scale. In particular:
 odd d: alpha=1, linearly small near-maximum measure;
 even d: alpha=1-log 2/(2log d), a strictly lower exponent.
The maximum set's fractal structure is directly visible in how many almost-maximal flows a uniform density parameter can support. This is a genuine normalized counting statistic rather than a picture-only correspondence.

The finite terminal states of 173 are first-exit candidates at the final read; this result measures the exact loss when they cannot propagate indefinitely. Roots: [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [MRB Poisson eta seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mrb-poisson-exponential-cutoff-and-eta-seam.md), [doubling limit endpoint vs fiber entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md). Connects the peer Smith phase-tail logarithmic tariff with an exact geometric-renewal scaling. Not a claim that actual Rule30 or prime arrays have this entropy function.
