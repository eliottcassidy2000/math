# The Gamma shell clock has a sharp two-read arrow of time

Use the stationary Gamma(2,1) process of [Shannon’s forward/backward shell transitions](https://github.com/eliottcassidy2000/abstract-structures/blob/b72ba0fdb51cbf6a234a9153c39cc00e78943ba6c53d/research/project03-marked-spine-log-poisson-clock-and-late-mass.md#log-depth-process-forward-beta-losses-backward-exponential-repairs), in the exponentially decaying clock direction. The same transition follows from the [matched two-scale Gamma process](https://github.com/eliottcassidy2000/absolute-shtuka/blob/769c56414ba544093c0b6718d23f835b099261d6/sources/project03-two-scale-gamma-process-log-radius.md). This is a comparison of the two directions of the limiting stochastic process, not a finite-depth estimator or a geometric time reversal.

Let P_h be the law of the ordered pair of stationary loads h apart in the decaying direction, and P_h^← the swapped pair law. With total variation in [0,1],
```
d_TV(P_h,P_h^←) = 1 − 8 h² + o(h²),  h↓0.
```
With exactly equal prior odds, the optimal error probability is therefore 4h²+o(h²). If one retains only whether the second load is larger than the first, the optimal error is 2h+O(h²). The scalar Gamma marginal and the lag covariance do not reveal either distinction.

## Full pair: both continuous densities can overlap only in a thin wedge

Let a=e^(−h) and k=1−a. Given X=x, Y=a x+I where I is independent and is zero, Exp(1) or Gamma(2,1) with probabilities a², 2ak, k². The singular support is the ray y=ax, of mass a². Swapping puts its singular mass on x=ay, a distinct ray, so the singular parts have no common mass. The common continuous region is ax<y<x/a. In y>ax the forward continuous density is
```
f_h(x,y)=x e^(−x) [2ak+k²(y−ax)] exp(−(y−ax)).
```
The other density is f_h(y,x) on x>ay. The total variation deficiency is the integral of their pointwise minimum over the common wedge. Substitute y=x(1+h v). The wedge endpoints in v tend to −1 and +1. At fixed x>0 and −1<v<1, both densities divided by h tend to 2x e^(−x); the Jacobian is hx. For sufficiently small h the strip in v is bounded and the divided density times x is dominated by a constant times (x²+x³)e^(−x/2). Dominated convergence gives the overlap coefficient
```
∫_(−1)^1 dv ∫_0^∞ 2 x² e^(−x) dx = 8.
```
The h² error is not just a bound from the probability of no jump: even when at least one jump occurs, both directions could fit the same exact pair only in the narrow wedge.

## Sign only and the entire continuous trajectory

For sign-only observations Y>X iff I>kX. From the exact innovation mixture and the Gamma(2,1) transform of X,
```
P_h(Y>X) = (2k+k²+k³)/(1+k)³ = 2h+O(h²).
```
The swapped law complements this probability, with no ties. The sign test discards the relative change magnitude used by the thin-wedge test. If instead the entire continuous-time trajectory over a nontrivial interval is observed, the path laws are mutually singular: between jumps the decaying clock has derivative −X while the reversed clock has derivative +X. The process is positive and has finitely many jumps on each compact interval in either direction. Hence the derivative sign is an exact distinguishing event even when neither observed path has a jump.
