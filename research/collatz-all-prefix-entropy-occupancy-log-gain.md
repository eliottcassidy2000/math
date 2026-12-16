# All-prefix charging almost doubles the logarithmic Collatz occupancy gain

Start from the [recursive same-orbit occupancy estimate](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md), but charge a marked start whenever **any** prefix contracts enough. The contraction threshold depends on time so that charges from different prefixes can be summed without assuming their images are disjoint.

Let alpha=log_3 2, theta=H_2(alpha), and lambda=log(alpha/(1-alpha))/log 3, where plain logs are natural. For either signed shortcut and any forward-closed positive set on which that shortcut is injective, uniformly in the set and the position of the interval I of length X,
```
#(S intersect I) <<_r X^theta / log(2X)^r
for every r < 3/2 - lambda/theta = 0.9862105455...
```
In particular r=0.98 works, improving the previous exponent 1/2 on the logarithm, with the same power theta. This is a bound for one nonrepeating orbit or one cycle, not a count of seeds and not an exclusion of escape.

## 1. Charging the first sufficiently contracting prefix

Set k=floor(log_2 X). For a parity word write W_t=o_t log 3-t log 2. Choose c>1/theta and a large constant D. Assign a start to its first prefix t<=k with
```
W_t <= -D - c log(t+1).
```
Within that class group further by its exact odd count o_t. Each such cohort transfers injectively to one translated interval of length at most
```
X e^(-D)(t+1)^(-c) 3^(-j) + O(X^gamma+1),
gamma=log_2(3/2), j>=0.
```
Here j indexes successive allowed odd counts downward, and the carry bound from iterating the affine formulas is O((3/2)^t). This remains true at arbitrary heights because the slope is fixed within the cohort and the possible carries lie in a bounded window independent of the start.

Let phi(X)=X^theta/log(2X)^r. For any fixed gamma<rho<1, the O(k²) cohorts with linear part below X^rho together cost at most O(k²) times the inductive bound at O(X^rho), which is o(phi(X)) times the induction constant. In the other cohorts the logarithms are comparable to log X, and the sum of the ratios phi(length)/phi(X) is bounded by a constant times
```
e^(-D theta) sum_(t>=1) (t+1)^(-c theta) sum_(j>=0) 3^(-j theta).
```
It converges and can be made arbitrarily small by increasing D. Thus the union of the charged cohorts costs at most half the desired inductive bound for sufficiently large X. Integer interval lengths may be rounded up; the O(1) term covers that, and all destinations used in induction are strictly shorter.

## 2. An elementary ballot estimate for the survivors

Uncharged words satisfy min_(t<=k) W_t >= -a, with a=D+c log(k+1). Give parity symbols independent probability alpha for 1. Then W is a centered walk with bounded steps and positive variance. A specified word of endpoint z has probability 2^(-theta k) exp(lambda z). Under this tilted measure,
```
Pr(min W_t >= -a, W_k=z) <= C (a+1)(z+a+1) / k^(3/2)
for z>=-a.
```
Here is a self-contained estimate. For such a bounded centered walk, the probability of staying above -A for n steps is O((A+1)/sqrt n). If A>=sqrt n the bound is trivial. Otherwise stop on first exit from [-A,sqrt n]. Bounded overshoot and the mean-zero martingale give O((A+1)/sqrt n) probability of exiting above. For the probability of not exiting by n, stop the square martingale at this exit or an arbitrary finite cutoff: the squared stopped position has expectation at most (A+B)(sqrt n+B), where B bounds the overshoot. This follows by bounding the square by the secant line on that interval and using mean zero. Consequently the expected exit time is O((A+1)sqrt n), giving the same bound by Markov's inequality.

Now divide the k steps into three blocks of comparable sizes. The first has the forward survival requirement with barrier a. The reversed and negated last block has the survival requirement with barrier z+a. These block conditions are independent. Conditional on the two outer blocks, requiring exact endpoint z imposes one exact binomial count on the independent middle block, with maximum point mass O(k^(-1/2)) by Stirling. Multiplying proves the estimate.

The possible z at fixed k are spaced by log 3, and lambda>0. Summing the tilted estimates with weight exp(-lambda z) over z>=-a gives the following unweighted word bound:
```
O(2^(theta k) e^(lambda a) (a+1) k^(-3/2))
 = O(X^theta (log X)^(-3/2+c lambda) log log(3X)).
```
Each word codes a unique starting residue mod 2^k, hence at most two starts in I. Choose c just above 1/theta so that r<3/2-c lambda; then the last logarithm is absorbed. The survivors pay a fixed multiple of phi(X), and the charged cohorts were absorbed with half the induction constant, so the claimed bound follows.

## What changes on the same marked orbit

Using the [convergent table-label product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md), for a fixed nonrepeating seed the bare multiplier exceeds
```
j^(1/theta) (log j)^u
```
at density-one times for every u<(3/2-lambda/theta)/theta=1.03816496... . Indeed the exceptional heights through time N occupy an interval of length O(N^(1/theta)(log N)^u); the new occupancy bound is o(N) if theta*u<r. The old logarithmic threshold was 1/(2theta)=0.52634... . At p=theta the reciprocal-multiplier series with a log weight (log(2+A_j))^(-q) converges for any q>1-(3/2-lambda/theta)=0.01378945..., by dyadic summation. The power threshold for escape has not changed. The nonrepetition assumption is used only for the fixed-t injection, not for any unproved uniqueness of first-crossing endpoints.
