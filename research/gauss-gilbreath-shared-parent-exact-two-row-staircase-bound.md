# Exact two-row Gilbreath bound with a shared parent

Let D be the adjacent absolute-difference operator on nonnegative integers. A cell two rows below three uncertain entries A,B,C is
[
D^2(a,b,c)=\left||a-b|-|c-b|\right|=\min(|a-c|,|a+c-2b|).
]
Estimating its two one-row parents separately forgets that they share b. Estimating only by the same-parity distance |a-c| forgets the second comparison. One can take them together **before** maximizing, without enumerating the box.

**Sharp upper rule.** For any three nonempty finite sets A,B,C, let b_- and b_+ be the extreme members of B. For each of these two values set U_A(b)=max_{a in A}|a-b| and L_A(b)=min_{a in A}|a-b|, and likewise for C. The exact maximum over the independent box is
[
\max_{b\in\{b_-,b_+\}}
\max\{U_A(b)-L_C(b),U_C(b)-L_A(b)\}.
]
For fixed a,c, the minimum expression for D² is nondecreasing in the distance of b from (a+c)/2, so one of the two extreme b values maximizes it. When b is fixed, the two distances have independent choices; their greatest separation is between opposite extrema. On a residue interval x≡r mod m, the upper read uses a far endpoint and the lower read uses the nearest allowed point. Thus the formula costs a constant number of arithmetic operations per diamond. With equal spacing m, the exact lower bound is also cheap: take the smaller of the distances to zero of A−C and (A+C)−2B. The first is a single step-m progression. For the second, if A+C has at least two points its step-m intervals translated by 2B touch or overlap on that grid, so there is again a single step-m progression. If A+C is singleton use the step-2m progression directly. These two endpoints and the forced residue mod m give a valid next box; they do not assert that all values inside it are attained.

**Strict gain over both simpler estimates.** Take A={0,2,4,6}, B={1,3}, C={3,5}. The two separate one-row bounds give an upper cap of 5, and max |a−c| is also 5. The exact joint upper cap is 3. At b=1 the far/near reads for A are (5,1) and for C are (4,2); at b=3 they are (3,1) and (2,0). Dilation by any positive integer scales this gap. Exhaustively checked the upper formula on all 46,656 parity boxes with endpoints from 0 through 10.

**Leading-wall use.** Start from the half gaps h_i=(p_(i+2)−p_(i+1))/2 with p_1=3 in zero-based prime indexing. The first gap from 2 is 1; every other gap is twice one of these half gaps. If w_t is the leading entry after t applications of D to the gap row, then w_0=1 and w_(t+1)=|w_t−2(D^t h)_0|. Thus the first failure at depth t+1 is equivalent to (D^t h)_0≥2 provided all earlier checks passed. Whenever the exact-box diamond bound gives an upper cap of 1 at that boundary test, it certifies this step for every admissible joint input compatible with the box. Also, following the larger endpoint at each backward two-row step yields a parity-preserving high path for any failed cap; it cannot jump to the middle input. The middle input still controls whether a potential path actually survives.

This is a stronger local bounding rule, not proof that the prime gaps furnish boxes closing at every depth. The independent-box abstraction only becomes looser if diamonds at different heights share more data than the box retains. Archive links: [two-hole staircase fibers](https://github.com/eliottcassidy2000/math/commit/a4105c31a571cff4d7689d527ddbee10c4821418), [stride-two Fibonacci collisions](https://github.com/eliottcassidy2000/math/commit/2254d44e66766f51ce816f9de3020ac28540d388), and [parity joins in height-16 cones](https://github.com/eliottcassidy2000/math/commit/d4073e1e30cee48aa767bd59e3f4e58fb0c45263).
