# A marked switch replaces one weight in the analytic lane reconstruction

[Erdős's two-ledger theorem](https://github.com/eliottcassidy2000/math/blob/fbec304ce2c84ef21fadd766b7932ba5e5bad6dd/research/erdos-gilbreath-two-weight-tangent-ledgers-identify-lane.md) recovers the analytic lane using two different power weights. One weight also suffices if the locations of the exact count switches are retained. The switches alone have an exact interpretation: they determine an analytic **involution**, and forget precisely the scale parametrization of its invariant. This concerns exact Gaussian-atlas data, not primality.

Suppose s is known, g(z)=Mz−Delta(z), g(s)=g'(s)=0 and g''(s)>0, and the analytic two-count atlas holds at all sufficiently late cells. Write phi(z)=g(z)/z. In cell k, the switch total D_k satisfies
```
k g(D_k/k) = (k+1) g(D_k/(k+1))
  iff  phi(D_k/k) = phi(D_k/(k+1)).
```
These two arguments straddle s. The simple quadratic minimum gives a unique local analytic involution sigma that exchanges the two inverse branches of phi: in the analytic coordinate w=(z−s) sqrt(phi(z)/(z−s)²), it is w to −w. Thus the measured D_k determine sigma exactly, since they give infinitely many values sigma(D_k/k)=D_k/(k+1) accumulating at s.

## What the switches forget

Two such normalized analytic loss functions have exactly the same late switches if and only if they have the same involution. For a fixed involution, every analytic phi having that involution is precisely
```
phi(z) = F(t(z)²),   t(z)=(z−sigma(z))/2,
F(0)=0, F'(0)>0.
```
Indeed t is a local coordinate with derivative 1 at s, and sigma sends it to its negative. Analytic invariants are precisely even series in t. Conversely such F is monotone on a sufficiently small positive interval, so this formula gives exactly the same paired inverse branches. The data lose a whole analytic one-variable germ, not only the overall size of the curvature.

## Why one tangent ledger restores exactly that freedom

Fix any p>0 and keep the exact power-weighted curvature tail at all sufficiently late tangent totals. Subtract successive readings and remove the common constants and powers of the midpoint n, as in the two-ledger theorem. The result is one analytic cell integral J(1/n), hence determines its germ.

Suppose two F's first differ in degree r≥1. Since t(z)=z−s+O((z−s)²) and g=z phi, their lane losses first differ in the even degree m=2r. Write delta A_m for the difference in the coefficient of y^m for g(s(1+y)). It is nonzero. Both moving switches are the same. At first order in 1/n the branch differences contribute delta A_m h^(m−1) times u^m on the left and (1−u)^m on the right, where h=1/n. The phase correction, the common moving endpoint and the weight can only enter higher orders. Thus the first cell-integral discrepancy is
```
delta A_m h^(m−1) / [2^m (m+1)].
```
It cannot vanish. This also gives a triangular reconstruction for the coefficients of F in ascending order, after computing the invariant coordinate from the switch. The two marked observations recover the lane apart from the affine tangent term MU, which never enters g.

Equivalently, the ledger sees the first new even coefficient with the displayed multiplier. At an odd degree m≥3, the switch sees it already at order h^(m−2): its center shift changes by −delta A_m/[2^m A_2] at that order. The linear-in-phase slope of the branch difference is 2 A_2 h; the odd perturbation contributes 2 delta A_m (1/2)^m h^(m−1) at the midpoint. This second calculation gives a direct alternating coefficient extraction without first solving for the full involution. Both are identifiability results for exact model data, not stable inversion statements for prime data.
