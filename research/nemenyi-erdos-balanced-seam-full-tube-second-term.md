# Exact second term for the entire balanced-seam carry tube

Write T_h for the radius 2^(-h) neighborhood of the closure of all nonempty balanced dyadic seams and μ for the four-label omission reference carry law. The [full tube theorem](https://github.com/eliottcassidy2000/math/blob/5be83b140fb0e122ea1177d2384c5b33959351dc/research/nemenyi-erdos-balanced-seam-full-tube-carry-mass.md) gave the leading term and an order-one normalized remainder. The exact second term is
```
μ(T_h)/(3/4)^h = (1183/4374) h + 20891/8748 + o(1).
```
The windows around noninteger seams of depth at most h−2 account for the slope, but their normalized constant is negative. The closure and deeper windows add **11713/2916**, a positive constant.

## Disjoint shallow term

Use the [pooled two-profile expansion](https://github.com/eliottcassidy2000/math/blob/4a46f482d1f4f2889d7f7bcdd8879f2776bd82f4/research/hadamard-erdos-balanced-seam-pooled-absolute-zoom-law.md), or sum the rung weights directly. Put q=2/3 and N=h−5. In units (91/1458)(3/4)^h, the concentrated component sum is
```
(13/3)N - 7 + 6 q^N + q^(N-1).
```
The origin sum tends to (81/182)(13/3) times the sum of q^k for k>=2, which equals 18/7. Thus the normalized shallow constant is (91/1458)(−65/3−7+18/7).

## The residual shape at one anchor

Keep the mark from the [exact coordinate language](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md). For a fixed ladder anchor, the deeper centers are on one side, at relative distances 6,3,3/2,3/4,... in units of 2^(-h). After thickening by one unit and adjoining the anchor they give the signed set [−1,4] and [5,7], with positive sign pointing toward its own ladder. At 1 this shape appears on both sides. At a fixed anchor and sufficiently large h these intervals do not intersect any shallow window: the nearest shallow center on that ladder is 12 units away. Other ladder anchors and seams are eventually absent near the fixed anchor. Indeed the only limits of the other chains are their own anchors and the two endpoints. No fixed anchor is a shallow noninteger balanced seam: at minimal depth ell, a left anchor has numerator 1 while all left-long centers have numerator at least 13, and a right anchor lies only one unit below 3/2 while a right-long center is at least 13 below. The two short chains cannot hit those anchors either: their distance to 1 is 3 times a dyadic unit, whereas right anchors are at least 1/4 above 1, and left anchors are at most 1/2.

Under the normalized inward F law zoomed to radius 8 units, put
```
J = F([0,1/2]) + F([5/8,7/8]) = 5696/6656,
K = J + F([0,1/8])            = 8504/6656.
```
At depth three the cumulative numerators of F are 0,2808,3744,4248,4992,5352,5664,6056,6656; these follow by contracting the eight suffix cylinders from row (0,0,0,6,1,0) against the usual terminal column. In the normalization by (3/4)^h the two one-sided coefficients at an anchor of minimal depth ell are both (64/27) times 13b/(144*6^ell). The G component tends to zero at each fixed anchor.

The coefficient without the factor 64/27 is 13/36 on each side of 1. On the left ladder the coefficient is (13/36)q^ell, ell>=1, summing to 13/18. On the right it is 13/324 for ell=2 and (13/144)q^ell for ell>=3, summing to 13/108. For the left ladder, the common prefix is the pure-u row of mass 4^(ell−1); on the right, ell=2 has row (0,4,0) while larger ell have pure-u mass 4^(ell−2). Contracting against (16,4,0) gives the coefficients above. The two fixed endpoints 0 and 3/2 have no F term: at 0 the origin row stays on its weight-4 loop, and at 3/2 the common prefix is the initial row e_1 with leading coefficient zero.

The full-tube estimate bounds the omitted ladder tails by O(q^L) uniformly in h in this normalization, after keeping the first L anchors. The much deeper anchors cluster near 0 and 3/2, where the fixed-multiple endpoint masses are O(2^(-h)). One can therefore take the fixed-anchor limits and then send L to infinity. The total residual constant is
```
(64/27) [(13/18) J + (13/18+13/108) K] = 11713/2916.
```
Adding the shallow constant proves the expansion. Numerically the new expansion predicts 19.67684 at h=64, inside the independently bracketed full-tube interval [19.6742,19.6791].

Scope: dyadic radii under the reference carry law. This is not the Lebesgue tube's coefficient, not an off-phase expansion, and not a proof of an unrestricted Erdős problem.
