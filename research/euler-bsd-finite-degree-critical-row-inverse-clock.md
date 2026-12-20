# The critical precision-row switch has an exact inverse clock

[The discrete Chapter 15 row law](https://github.com/eliottcassidy2000/math/blob/0a43dcaa0632809efb4fe3b97f8c204d1c8c0ed7/research/bsd-finite-degree-critical-prime-band-discrete-row-law.md) gives a maximum over integer precision rows. This note gives every switch explicitly and separates the first true integer penalty from the ordinary slanted-boundary penalty. No arithmetic transfer or growing-prime uniformity is asserted.

Write c=49/50, k=t/(40c), and let F(t) be the normalized optimum. For each m≥1, the transition between m and m+1 rows is at
```
t_m=40c [ (sqrt(m+1)−sqrt(m)) /
          (sqrt((m+1)(m+2))−sqrt(m(m+1))) ]².
```
The positive square roots of the two competing rewards are affine functions of sqrt(k). Equating them gives t_m. At such a tie no other row wins: the continuous reward on its positive branch is strictly increasing and then strictly decreasing. Its maximum lies between the two integer candidates, and all later omitted rows with vanishing positive part tie only with zero. Consequently the switches are ordered, and m is used on [t_m,t_(m−1)] with t_0=20c. The first switch reproduces the previously reported value.

## Separate the penalties at small t

Let m*=m*(t) maximize the same expression over real m. With δ=sqrt(k(m+1)), its stationarity equation is 1−2δ+k/δ=0. Hence
```
δ* = (1+sqrt(1+8k))/4,
m* = [1+sqrt(1+8k)]/(8k) − 1/2
   = 10c/t − t/(20c) + O(t²).
```
The identity for m* follows by using 2δ²=δ+k. The nearest two integers bracket the optimum. A Taylor expansion at m* gives
```
F(t) = 5c²/4 − c t/8 + t²/160
       − (t²/160) dist(10c/t, Z)² + O(t³).
```
Here the error is uniform for t→0 through all row switches: the second derivative of the full normalized continuous reward at m* is −t²/80+O(t³), its third derivative is O(t³) in a unit neighborhood, and replacing m* with 10c/t in the squared distance changes it by O(t). Expanding the continuous maximum gives the displayed smooth terms. Thus the first-order loss −ct/8 comes from the short-side counting boundary, **not** from choosing an integer maximizer. The first integer penalty is a squared sawtooth at order t². In particular the scalar profile converges smoothly to its leading constant to first order even when the maximizing row switches repeatedly.

The calculation concerns the local limiting profile only. A corresponding secondary term after summing over a growing prime bank would also need estimates uniform as t goes to zero together with the arithmetic parameters.
