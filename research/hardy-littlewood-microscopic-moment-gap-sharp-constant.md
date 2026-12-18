# The exact large-moment price of the microscopic Hardy–Littlewood escape

Fix 2/3<μ<1/sqrt(2 log 3). Write δ=μ−2/3, ν=2μ², f_j=(j/ν)e^(−j/ν), and F=2f_1/3. On cyclic integer tapes of common mean tending to μ, let S_K be the limiting supremum of the one-hit score subject to E M_i²≤K. The [strict moment gap](https://github.com/eliottcassidy2000/abstract-structures/blob/2ac7f22b73dfb5b0f65c3ed45f0eff7768e2af85/abstract-concepts/hardy-littlewood-microscopic-mean-escape-and-moment-gap.md) has the sharp leading constant:
```
lim_(K→∞) K(F−S_K) = F δ².
```
Thus the best way to hide the mean surplus at leading order is not by isolated high cells. It is by putting them together into a rare high segment, which has only two interface regions. The theorem concerns model tapes, not the moment or score of actual prime blocks.

## Construction

Take a long region of periodic 011 and one region of constant integer value a. Set the latter's limiting fraction to p=δ/(a−2/3), so the mean is μ. Its second moment is 2/3+δ(a²−2/3)/(a−2/3). Choose integer a=K/δ+O_μ(1) below the budget (for example floor((K−1)/δ)−2 for large K). The two regions can be joined in a large cycle with only a bounded number of interface reports, so the limiting score is (1−p)F+p f_(2a²). Since f_(2a²)→0 and Kp→δ², this gives the upper bound on the optimal gap.

## Delete the high sites, not their marginal scores

Consider near-optimal tapes with gap D=F−E f_B=O_μ(1/K); others are irrelevant by the construction. The earlier clipping estimate gives clipped positive density 2/3+O_μ(D) and Pr(M≥2)=O_μ(D). Set a growing integer threshold A=floor(sqrt(K)). The contribution to mean surplus from 2≤M<A is at most A·O_μ(D)=o(1). Thus E[M 1_(M≥A)]≥δ−o(1). If p is the fraction of high sites, Cauchy–Schwarz implies Kp≥(δ−o(1))².

Now delete all high sites, preserving the cyclic order of the remaining counts. Any old report whose three inputs were all low appears unchanged in the shortened tape: its own site and two successor sites are still consecutive. Every other old report is zero or at most f_A, since a positive pool using a high factor has size at least A. There are at most 3pN such old reports, where N is the original tape length. The shortened tape is an *unconstrained* integer tape, so by the [unconstrained sharp envelope](https://github.com/eliottcassidy2000/math/blob/bd9c798c9ee4ce1e3c213cf826bcadd0b89c5f17/research/hardy-littlewood-one-hit-sharp-microscopic-scale-fence.md) its total score is at most (1−p)NF. Its new seam scores are nonnegative, so the unaffected old reports have total no larger than this. Therefore
```
D ≥ p(F−3f_A).
```
Multiply by K and let K→∞. This recovers the construction constant exactly. All estimates can be made on finite tapes with calibration error tending to zero before the K limit. A high-site mask may destroy at most three old reports per high position, but it charges only the high positions against F; this distinction is needed for the sharp constant.
