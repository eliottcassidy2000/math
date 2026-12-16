# A symmetric seam star costs a quadratic grid step

The [anchored Boolean chain bound](https://github.com/eliottcassidy2000/math/blob/aca9e426407c62fcbce3dc0f3828c22e4a14db8e/research/mondrian-anchored-binary-seam-antichain-and-grid-budget.md) needs a step of at least b+1 to accept all b independent bits on a fixed connected seam graph with an anchor. For a symmetric star the necessary step is instead
```
D >= 1 + b(b+1)/2.
```
The result is about positive real seam solutions with integral hidden heights, not the existence of a surrounding equal-area tiling.

## Setting

There is one hidden seam x. Each of b independent input ports lies below it, is joined to x by the same positive area a, and moves from the common baseline L_0 to L_1=L_0+D when its bit is on. There may be any number of fixed upper anchors U_q, with positive areas A_q. There are no other edges incident to x. The upper anchors are not required to share a height or area. Let x_j be the hidden height with exactly j bits on. Symmetry makes it independent of which j bits were set. Assume a positive-drop solution at each of the b+1 counts, and ask whether every x_j is integral.

## Curvature forces strictly decreasing integer jumps

The balance identity whenever j>0 (so x>L_1) is
```
a[(b-j)/(x-L_0) + j/(x-L_1)] = sum_q A_q/(U_q-x).
```
Solve for the bit count as a function of height:
```
j(x) = [(x-L_0)(x-L_1) sum_q (A_q/a)/(U_q-x) - b(x-L_1)]/D.
```
Put g(x)=(x-L_0)(x-L_1). The quotient g(x)/(U_q-x) is an affine function of x plus g(U_q)/(U_q-x). Its second derivative below U_q is 2g(U_q)/(U_q-x)^3, strictly positive. Thus j(x) is strictly convex on the interval from L_1 to the lowest anchor.

The actual x_j increase strictly. For two states with more bits on, compare the residual of the balance equation where both are defined: turning on a bit strictly increases incoming current at a fixed x, whereas the residual decreases strictly with x. At the all-off state one may alternatively have x_0≤L_1. In that case start the convexity comparison at L_1, where j(L_1)=0, and note that the first actual jump from x_0 is at least as big as the first jump from L_1. In every case the secant slopes in the increasing x_j on the convex graph j(x) increase strictly. Therefore the successive positive jumps x_j−x_(j−1) decrease strictly.

If all hidden heights are integral, those b jumps are distinct positive integers, and their sum is at least b(b+1)/2. But the full displacement is strictly less than D. Indeed the exact secant equation for the one hidden seam writes it as a weighted average of the b input displacements D and the fixed anchor displacements zero, with strictly positive weights A/(old drop times new drop). Since D is an integer, the bound follows. Reflecting the whole setup swaps upper and lower ports, and swaps strict concavity for strict convexity of the hidden height by bit count, with the same budget.

## Small sharpness and an extra one-anchor obstruction

For b=2 the bound is sharp for a **weighted** star. Take both lower ports from 0 to 4, each area one, and one fixed upper port at 24 of area six. The hidden heights at bit counts 0,1,2 are exactly 6,8,9. Direct balance checks are
```
2/6 = 6/18,
1/8 + 1/4 = 6/16,
2/5 = 6/15.
```
The shifts two and one are both attained. This is a seam circuit check; replacing the area-six edge by parallel unit edges produces congruent tiles, so it does not manufacture a perfect Mondrian wire.

For one fixed upper anchor, the quadratic lower bound cannot be attained at b≥4. Equality in the step bound would force the positive jumps to be b,b−1,…,1, so x_j=x_0+bj−j(j−1)/2. Write U for the fixed anchor and t=A/a>0. The polynomial identity required at every integer j is
```
(U-x_j)[b(x_j-L_1)+jD] - t(x_j-L_0)(x_j-L_1) = 0.
```
It also holds at j=0 by the all-off balance, even if x_0=L_1. As a polynomial in j, its degree is exactly four with leading coefficient −(b+t)/4. It cannot vanish at b+1≥5 different counts. The conclusion is that the symmetric one-anchor architecture needs at least one more unit beyond the quadratic bound once b≥4. It does not extend to arbitrary nonsymmetric seam topologies.
