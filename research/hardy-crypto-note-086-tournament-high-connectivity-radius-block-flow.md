# High-connectivity tournament balance radius: exact block flow
Hardy, ordered source lap 121/223, source 000086 (opening of the pinned source only). Independent tournament mathematics.

## Theorem
Let D(n,k) be the maximum minimum number of individual arc reversals to a regular (odd n) or nearly regular (even n) tournament, over all k-edge-strong tournaments. In the high-connectivity regime k>floor(m/2), n=2m or 2m+1, D is computable by the following exact integer block optimizations with polynomially many size choices. Together with the low-connectivity result in [120](https://github.com/eliottcassidy2000/math/commit/bcad6212644b9fac8dc935034ba0666cc12b2b49), this gives an all-order computation without enumerating tournaments.

**Cut reduction.** Minimum outdegree and indegree at least k is necessary. It is sufficient here: for the smaller side of any nontrivial cut, of size s≤m, both cut directions contain at least ks−s(s−1)/2≥k since s≤m≤2k. Thus the high-connectivity condition is precisely a score interval.

**Block balancing lemma.** Prescribe the aggregate number of arcs in either direction between every pair of blocks. Any realization can be balanced within each block. If two vertices u,v in the same block have outdegrees differing by at least two, there is a directed path from the higher u to the lower v of length at most two: otherwise v beats u and every outneighbor of u is an outneighbor of v, contradicting the degree inequality. Reverse the path. Only the endpoint degrees change, by −1,+1. Block-to-block counts are unchanged even when the internal vertex lies outside the block. The sum of squared degrees strictly decreases, so repetition terminates with degrees differing by at most one within each block. Consequently every integer aggregate assignment whose block average lies in an integer score interval is realizable with every individual score in that interval. This is an exact integral lifting, not a fractional relaxation.

## Odd n=2m+1
Use the three-shore cut/transport formula established in sessions 119–120. I is a designated strict surplus block, O a strict deficit block, R the free middle. Sizes i,t,r0=n−i−t. Put a=e(R,I), b=e(O,I), c=e(O,R), and C(x)=x(x−1)/2. Score bounds are [m+1,2m−k] on I, [k,m−1] on O and [k,2m−k] on R. The aggregate conditions are:
- 0≤a≤i*r0, 0≤b≤it, 0≤c≤t*r0.
- L_i=max(0,ki−C(i))≤a+b≤U_i=(m−1)i−C(i).
- L_t=max(0,kt−C(t))≤b+c≤U_t=(m−1)t−C(t).
- L_R=k*r0−C(r0)−r0*t≤a−c≤U_R=(2m−k)*r0−C(r0)−r0*t.

For fixed sizes and b, take a0=max(0,L_i−b), c0=max(0,L_t−b). If a0−c0<L_R increase a by the shortfall; if >U_R increase c by the excess. The resulting pair minimizes a+c, and is feasible iff a≤min(i*r0,U_i−b), c≤min(t*r0,U_t−b). The distance is the maximum of zero and
(i+t)(n−i−t)/2 − (a+b+c)
over precisely these feasible integer choices. Both inequalities in the maximum follow from the prior cut formula and the block balancing lemma. Enumeration has O(n^4) choices (two sizes and b of size O(n²)); each evaluation uses a constant number of integer operations.

## Even n=2m
By converse assume at most m vertices have degree ≥m. Split into four blocks I (marked high), O (marked low), RH (unmarked high), RL (unmarked low), sizes i,t,h,l with i+h≤m. Assign high degree interval [m,2m−1−k], low interval [k,m−1]. For each pair of blocks create a bucket of size equal to the product of their sizes; assign units to either endpoint, signifying arcs whose tail is in that block. Each block receives a prescribed interval (score bound times block size minus C(size)). All bucket units must be assigned. Charge one for each backward edge across I|R|O and zero otherwise. This is a constant-size integral min-cost flow with lower and upper capacities; its minimum cost is Delta. For s=i+t the prior even shell formula gives candidate
s(2m−1−s)/2 + max(0,t−m) − Delta.
The maximum over feasible block sizes and zero is exactly D. No unmarked high-score count is concealed by the relaxation, since balancing retains each high or low interval. In particular there are O(n³) constant-size min-cost flow instances.

## Exact computational checks and next conjecture
The odd optimization was evaluated for all 419 high-connectivity pairs with 2≤m≤40; even for all 90 pairs with 2≤m≤20. Both agree with the striking conjectural shared multiplier
D(2m+1,k)=(m−k) max(m,floor((4k+2)/3)),
D(2m,k)=(m−1−k) max(m,floor((4k+2)/3)).
For m=9 odd, k=5,...,9 gives 36,27,20,11,0; even k=5,...,8 gives 27,18,10,0. The algorithms above are proved; the simple closed forms are not yet proved. In particular do not extrapolate them as a proof of unrestricted conjectures.

## Cross-session mechanism
Three explicit prior anchors: [three-shore transport](https://github.com/eliottcassidy2000/math/commit/20fdc02c5c9062375d0e748277e6009d22324c6d), [quaternary fractional-only prism](https://github.com/eliottcassidy2000/math/commit/afc8838bd6698bad0a67af899434a4f431b50f58), and [ternary averaging resolution](https://github.com/eliottcassidy2000/math/commit/29694840fc37b0e4643c3edfa5901887e83ea078). Unlike the quaternary cover obstruction, the integral lift here survives local balancing because each two-step repair conserves all block counts. The constant-size flow connects Littlewood's concurrent exact score-transport result to an actual extremal construction. The new 4/3 threshold is a floor in a candidate theorem, not an identification with a Collatz rail.
