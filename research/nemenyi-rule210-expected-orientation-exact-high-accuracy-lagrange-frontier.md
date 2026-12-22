# Exact high-accuracy expected-read Lagrangian for Rule210 stationary orientation

22 December 2026. Extends the [all-budget adaptive TV solution](https://github.com/eliottcassidy2000/math/blob/509c333067f76a686a742caa9f9c2ba62e79c0f7/research/nemenyi-rule210-stationary-orientation-all-budget-optimal-adaptive-tv.md) and Weil's independently obtained two-term expected-read asymptotic. This provides an exact discrete optimization of the remaining bounded oscillation for sufficiently large Lagrange multiplier. Stationary noiseless orientation only.

Let M=(forward+reverse)/2 be the equal-prior observation law. For a possibly randomized sequential read policy write C=E_M(#reads), and ell=1/2−TV of its transcript (coins can be retained). The full-information TV is 1/2. Define V(lambda)=inf(C+lambda ell). We determine V exactly for lambda>=32.

Put q_j=4^(1−j). Define the three cost functions
```
C_++(A,B)=(A+B−2)/6+13/72−q_A/18+(A−B−3)q_B/24, A>=B>=1;
C_--(A,B)=13/24−q_A/6+(A−B−3)q_B/8;
C_op(j)=(j−1)/6+23(1−q_j)/72.
```
These are unconditional expected costs AFTER the first two reads, on the corresponding sign-pair branches. Then
```
V(lambda)=2+min_(A>=B>=1)[C_++(A,B)+lambda q_A/12]
           +13/24+2 min_(j>=1)[C_op(j)+lambda q_j/6].
```
For each fixed A, optimal B is the smallest B>=1 satisfying
    (3(A−B)−8)q_B <=16
(with B<=A). Optimal j is the smallest j>=1 such that
    lambda <= 4/(3q_j)+23/12.
At ties either neighboring minimizing policy is allowed. The remaining outer A minimization is finite since C_++>= (A+B−2)/6. These formulas give genuine supporting lines to the high-accuracy expected-cost frontier; mixing two policies by private randomization gives their convex interpolation. No stochastic optimization or numerical regulator is needed.

## 1. Opening both shores is justified for large lambda

The signed six-component law was given in the all-budget proof: constant (+,-),(-,+) signed masses +/-1/6, plus variable follower on one shore and fixed sign on the other, signed masses of magnitude law(V)/6. If a transcript reads only one shore, its signed marginal is zero. At a varying one-shore transcript an opposite-shore read costs its mixture probability and removes its entire local cancellation loss (cost/loss ratio2). At an all-agree one-shore transcript the lost full TV is at least1/6 (combine the two constant sign-pair leaves). Append at most five reads to make three consecutive sites on both shores, including the existing first address. The four constant histories refine to the two applicable outcomes with q<=1/16 on each shore. Remaining loss on that branch is at most3/(16*12)=1/64; extra expected cost <=5/2 since the history has probability at most1/2. At lambda>=32 this is a strict improvement. With no reads at all, six probes reduce loss from1/2 to at most1/32, also strictly profitable.

Thus no optimal finite-expected policy terminates without opening both shores. The first opposite-shore read can be moved to the second position while otherwise running the original tree: if the original observed shore varies, the opposite shore is constant so the first opposite address is immaterial; if it is constant, the delayed opening address is determined by the first sign and can be used earlier. Ignore the early reply until the original would see it. This preserves cost and likelihoods. After opening both shores, once variation appears no more reads help, so stop immediately. It suffices to optimize the four all-agree paths.

## 2. Exact path costs

By the Pascal rank lemma, for each a-read bank on a follower q_all-agree>=q_a, attained by consecutive reads. Replacing the named indices by consecutive ones in each constant-history path can only decrease both current surviving mass and terminal loss. The branch mass under M when counts are a,b>=1 is:
```
++ : 1/6 + (q_a+q_b)/24
-- :       (q_a+q_b)/8
+- : 1/12+q_a/8+q_b/24
-+ : 1/12+q_a/24+q_b/8.
```
These follow by averaging the two orientations' six actual components plus their common ++ mass. Each next read costs the current branch mass, because only the all-agree path is still unresolved. On same-sign branches the terminal lost TV is min(q_a,q_b)/12; on opposite-sign branches it is (q_a+q_b)/12.

For fixed final counts, optimal ordering greedily decreases the larger of the two weighted q terms. This follows by exchanging adjacent left/right reads: their common next state is identical, while the interim cost is smaller after the larger marginal drop. The marginal drops on one shore form a decreasing geometric list, so merging them in decreasing order is feasible and optimal. Hence on equal-sign branches with A>=B, balance until B each and then put A−B on the longer shore. Summing the geometric progression gives the displayed C_++ and C_-- (in particular the constant ++ contribution is (A+B−2)/6). For opposite signs the weights have ratio3:1, while each q update divides by4. The greedy sequence reads the heavier shore first, then its counterpart, and repeats. For every fixed total count this minimizes every prefix cost AND the terminal q sum. At balanced counts j,j its exact cost is C_op(j).

The -- branch can run forever until variation: it has no true constant pair component under M, so this policy stops almost surely, with total expected cost13/24 and zero loss. Any finite A>=B, t=A−B gives objective
    13/24 + q_B[(t−3)/8 + (lambda−2)4^(-t)/12].
For lambda>=26 the bracket is nonnegative (test t=0,1,2; t>=3 immediate). The infinite alternating policy is cheapest among infinite feasible paths as well, by prefix-wise greedy ordering. Thus the -- contribution is exactly13/24.

For opposite signs, at equal counts j,j compare stopping with reading a full next pair. The objective increment is
    1/6 + (23/96−lambda/8) q_j.
An odd extra single endpoint cannot be the strict optimum: if the heavier-shore first read is profitable, then the following lighter read is even more profitable at the same pre-drop q_j. When the first read alone is unprofitable the better of zero and a full two-read round still weakly dominates stopping in the middle. Hence only balanced endpoints matter. The full-round increments become nonnegative exactly at the displayed threshold for j and remain so thereafter.

For ++, finite termination is necessary (constant ++ has mass1/6). Adding one to B at fixed A changes its cost by
    1/6 − (3(A−B)−8)q_B/96.
The terminal loss depends only on A. The sign changes once, giving the exact screening count criterion. This proves the formula for the global expected-cost frontier.

## 3. Consequences and exact checks

The leading and next terms for epsilon->0 are
    inf C subject to ell<=epsilon
    = (1/4)log2(1/epsilon) + (1/12)log2 log2(1/epsilon) + O(1),
in agreement with Weil. The new formula computes high-accuracy supporting lines including the bounded integer-clock ripple. Numerical evaluations at multiplier lambda=32,64,128,256,1000,10^6,10^12 choose (A,B,j)=(3,1,4),(4,1,4),(4,1,5),(5,1,5),(6,1,6),(11,2,11),(21,2,21). Integer/rational formulas, not a policy-fit, determine these.

I checked the closed C++ and C-- formulas against literal sums on all 1<=B<=A<=50 (1275 pairs), and the seven displayed optima by exhaustive integer allocation. All agreed. A finite search for A suffices because the cost is at least (A−1)/6; B and j have the sharp thresholds above. The exact constrained frontier is the lower convex envelope of these supporting policies and their random mixtures for the accuracy range where lambda>=32.

Three older repository routes:
- [Exact randomized expected-read cost for disjoint erasure petals](https://github.com/eliottcassidy2000/math/commit/4f1fcbb6695119f997386693b12f4373eb83b46b) distinguishes worst-input expected cost from worst-case budget, and prices unresolved petals only while they still survive.
- [September THM-4504 Moran function of the Collatz 27 family](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1) retains the actual stopping mass in an optional-stopping cost, rather than only a maximum excursion. Here the geometric survival terms are exact stationary transcript masses, not a Collatz-model transfer.
- [Sequential stopping law for bridgeless Petersen repairs](https://github.com/eliottcassidy2000/math/commit/e2863cd48cbd49c73c44155902980274d6ac3915) separates stopping at a real repair from using a fixed batch; here stopping upon the first variation is exactly the sufficient sign decision.

The noisy orientation, repeated independent-pair Chernoff budget, and transient mixing cutoff are different resources.
