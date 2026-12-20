# How many tapes are needed to reach the long-overlap mixture limit?

In the [long aligned overlap comparison](https://github.com/eliottcassidy2000/math/blob/0754893e23d53681a29f55e17d5f63e46359f235/research/gauss-gilbreath-long-overlap-exact-geometric-limit.md), fix block alphabet size A≥2, entrance length L, M=A^(L+1) edge labels, and q=e^(−τ/L) for fixed τ>0. Let V_K be the minimum TV from uniform using a mixture of at most K tapes with the same marked entrance. The critical order of K is M/L:
```
K = o(M/L)     ⇒ V_K → 1;
K / (M/L) →∞  ⇒ V_K → 1−e^(−τ).
```
Unequal mixing weights do not help the first implication, and equal weights suffice for the second.

For the lower bound, the first T edges on all K tapes have uniform mass at most KT/M but carry mass at least 1−q^T, irrespective of the mixing weights. If KL/M→0, choose T/L→∞ slowly enough that KT/M→0. This sharpens the single-tape support obstruction to exponentially many tapes.

For the upper bound, append iid uniform letters independently on each of K tapes. Drop the first L edges from each tape and renormalize the tail to mass one, calling its histogram Z. All surviving edge labels are uniform individually. More importantly, **two distinct windows collide with probability exactly 1/M even when they overlap**. At positive separation t<L+1, their union of L+1+t letters must have period t. Its t free letters among L+1+t give probability A^(−L−1). Disjoint windows have the same collision probability by independence. Summing all pair contributions in the squared norm therefore gives
```
E ||Z−U||₂² = (1−1/M) Σ_(j≥0) [(1−q)q^j]²
             = (1−1/M)(1−q)/(1+q).
```
Averaging K independent histograms divides this by K; Cauchy–Schwarz yields expected TV at most (1/2)√[M(1−q)/(K(1+q))]. At least one choice of K deterministic tapes attains this upper bound for the normalized tails. Restoring the first L edges yields V_K≤1−q^L+(q^L/2)√[M(1−q)/(K(1+q))]. The common-entrance reachability bound from the previous note supplies the opposite limiting inequality. The critical window K comparable to M/L remains open here. All constructions concern arbitrary tapes; no prime attainment is asserted.
