# Fourth-derivative endpoint control gives 447Δ on the original Artin grid

This sharpens the [449Δ convex endpoint estimate](https://github.com/eliottcassidy2000/math/blob/b8c099d38a1f5f005c1309894971e731477207d9/research/artin-uniform-bin-449-delta-convex-endpoint-budget.md) without a new normalizer or a different grid. The two positive envelope components have nonnegative fourth derivative; the trapezoid derivative correction can therefore use 1/12 in place of 1/8. Also the |G| term and the constant remainder should be compared *separately* against |G|+1. Together these give **447Δ** under the pinned hypotheses, as a paper bound and not a Lean patch.

## A better trapezoid constant

On a cell of length h, the kernel in trapezoid-minus-integral is (x−a)(b−x)/2, with average h²/12. If f″ is convex, replace it by its symmetric part about the midpoint; that part is increasing with distance from the midpoint whereas the kernel decreases. By the opposite-order integral inequality (or its double-integral proof), the trapezoid error is at most (h²/12)(f′(b)−f′(a)). The lower bound zero still follows from f″≥0. Summing and adding back the half endpoint gives the desired improvement.

The B component of the pinned envelope is a positive sum of rational and exponential terms with positive fourth derivatives. In the A component, the only possible negative fourth derivative is α exp(−x/2)(u/2+L+x/2−4)/16. If it is negative, L>5/2 implies u+x<3 and u≥1. The fourth derivative of just u²/[2(u+x)] is at least 12/3⁵, while the possible negative part is less than α/16≤1/128. Thus the A component also has f″ convex on the whole range.

## Constants and assembly

Repeat the 449Δ endpoint accounting with derivative coefficient Δ²/12. At u=1 the divided bound after removing λ/2 has the form (g₀−1/M+ka)L+25/384+ca, where
```
g₀=109/96,   k=817/384,   c=2351/768,
a=5/[16(M−1)],   ρ=25/64,   a≤ρ/M.
```
The u≥1 monotonicity is unchanged, because the modified coefficients only change positive decreasing terms. The leftover from the finite endpoint still pays at least 1/(3M), since g₀−ρc+(1−ρk)(5/2)>1/3. Thus the sum is bounded by C H for C=157/96+1/800: at u=1 the comparison reduces to
```
g₀ log(4)+25/384−157/96 ≤ (λ+1)/800+1/(3M).
```
The left side is <0.00372 by log(4)<1.38630. If M≤80, 1/(3M) suffices; if M>80 then λ>3 and the first term suffices. The B component bound is smaller than C by the same separated estimate in the 449Δ note.

With q<4261/10000 as already proved, the coefficient in `(640 C q |G|+(25/4)q²)/c1²` is at most max(640 C q,(25/4)q²)·(|G|+1), not their sum times (|G|+1). The maximum is <447 (the first entry is <446.33). Also 320q<447 for the inverse-c1 term. This proves the announced coefficient in the original form. The grid, common normalization and partition conditions are unchanged.
