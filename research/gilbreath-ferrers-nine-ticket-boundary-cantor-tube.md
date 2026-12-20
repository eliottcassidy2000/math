# The nine-ticket boundary is two ternary Cantor sets with identical two-color tube laws

[Euler's interval addresses](https://github.com/eliottcassidy2000/math/blob/636f7ffc6da0227eee72f28e199573f1d3305e7b/research/euler-ferrers-nine-ticket-exact-spend-interval-map.md) give the open intervals of the exactly attainable spend set E for (2,3,4) at r=1/8. The boundary has a simpler fixed-length address: instead of arbitrary part lengths plus side bits, it is two translates/reflections of one three-letter Cantor set.

## Exact boundary geometry

Write K for the boundary of E in the left lobe [0,2/9]. The central interval is [2/9,7/9], and the right boundary lobe is 1-K. The normalized left recursion from the interval proof is
```
E intersect [0,2/9] = E/8 union ((E intersect [0,2/9])+14/9)/8.
```
There is a strict gap between these child hulls, so taking boundaries gives
```
K=K/8 union (1-K)/8 union (K+14/9)/8.
```
The ordinary equally spaced Cantor set with digits 0,7/72,14/72 and scale 1/8 is symmetric about 1/9: complement every digit. For that candidate the reflected middle copy (1-K)/8 equals K/8+7/72. The other two translations are 0 and 14/72. Therefore this candidate satisfies the displayed compact-set recursion, whose solution is unique by contraction of Hausdorff distance. In particular
```
K = {(7/72) * sum_(j>=0) a_j 8^-j : a_j in {0,1,2}}.
```
The well-separated children give dimension d=log_8(3). The two full-color boundary lobes are exact copies, not just equal in dimension.

## The tube is microscopically color balanced

Set H=5/72 and J=5/9. At every length H*8^-n, n>=0, there are exactly 2*3^n infeasible budget holes and exactly 2*3^n feasible interval components of that same length. Indeed the hole counts come from the [infinite carry law](https://github.com/eliottcassidy2000/math/blob/76e2472783c67c6b1011c0fbc7fdb9c8d880f987/research/gilbreath-ferrers-overlapping-ticket-carry-counterexample.md), and Euler's components at exponent n+1 have the same size and count. The only unpaired component is the feasible central interval of length J. Thus at every resolution epsilon, within [0,1] the amount of feasible budget in the boundary tube minus the amount of infeasible budget in that tube is exactly min(2epsilon,J). Each open interval of length ell contributes min(2epsilon,ell) to its side of the tube, independently of where it lies. The boundary itself has measure zero.

There is an explicit nonconstant logarithmic oscillation. Put t=2epsilon<=H and choose k>=0 so H*8^(-k-1)<t<=H*8^-k, and theta=t/(H*8^-k). The infeasible part of the tube has length
```
S(t) = t(3^(k+1)-1) + (16H/5)(3/8)^(k+1).
```
Sum the long holes by count, and the remaining short holes by their lengths. The feasible part within [0,1] is S(t)+t. Taking the tube in the full real line adds t outside the two endpoints 0 and 1. Hence the full real-line tube length divided by t^(1-d) is exactly
```
H^d * (6 theta + 12/5) / theta^(1-d).
```
This positive nonconstant function has matching endpoint values at theta=1/8 and theta=1, so the boundary has finite nonzero lower and upper Minkowski contents but no single Minkowski content. The same leading oscillation holds within [0,1], since the external term is only t. In the thin tube the two colors approach equal mass even though the entire budget space has feasible share 7/9. All of this concerns the synthetic spend set.

## Exact relation to the finite zoom tail

[Euler's unconditional zoom law](https://github.com/eliottcassidy2000/math/blob/ec6e2af00dfd370cfa64d875b9b99c15158f470d/research/euler-ferrers-nine-ticket-exact-zoom-tail.md) and this tube law are the same profile after a change of scale. Write delta=8^-h. For every t>=H delta, not merely away from all small gaps,
```
P(R_h > delta+t) = P(R_infinity > t).
```
Indeed the finite carry gaps have lengths L_n+delta for n<h. Evaluating their positive parts at delta+t exactly removes the pad; the terminal and unit gaps contribute zero. Every omitted infinite gap is at most L_h=H delta, hence already inactive. Below t=H delta the two sides differ by exactly the tail contribution of the omitted infinite gap generations.

In Euler's notation F for the zoom correction, this also gives T(t)=2(3/8)^h F(1+8^h t) whenever H delta<=t<=H, with T the full real-line boundary tube length at epsilon=t/2. The finite final-interval correction cancels its counterpart from adding the exterior tube. To see the logarithmic oscillation directly on that side, put y=x-1 and J=8H. If J*8^m<=y<=J*8^(m+1), m>=-1, sum the finite geometric series in Euler's piecewise-linear formula to get
```
F(1+y) = y/3^(m+1) + (2/9)(8/3)^(m+1).
```
After division by y^(1-d) this gives an exact nonconstant periodic profile in log_8 y. The 'large-x' behavior of the zoom correction is therefore the same three-letter Cantor geometry as the small-t boundary tube.
