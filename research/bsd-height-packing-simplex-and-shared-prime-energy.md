# Near the height diameter, count simplex thresholds and charge shared prime collisions together

[Euler's basis-free packing test](https://github.com/eliottcassidy2000/math/blob/d8a20c72af570bf2fb96c13b0b1f29280911acd9/research/euler-bsd-height-packing-for-marked-chart-avoidance.md) makes a depth-k collision cost at least k log p−C_E in the squared Néron–Tate distance. Two elementary refinements strengthen the shallow-prime side of the avoidance certificate. The first gives exact Euclidean thresholds for the first few multiplicities. The second prevents charging the same height distance independently at every prime.

Let u_1,…,u_N be distinct candidates in a fixed Mordell–Weil torsion component, within a ball of radius R for the norm sqrt(Q) from canonical height. Write δ_p²=k_p log p−C_E and let B_p bound the number of forbidden congruence classes at p. The constant C_E is the height comparison from the packing note, and can also be replaced by any better common constant for the marked differences. All reduction primes are good.

## 1. The simplex cap

If a class contains m candidates, their mean c satisfies
```
m(m−1) δ_p²/2 ≤ sum_(i<j) Q(u_i−u_j)
              = m sum_i Q(u_i−c) ≤ m² R² .
```
This uses the Euclidean identity for Q and the fact that moving the center of a given set to its mean cannot increase its total squared radius. In particular, if δ_p²>2R², the class has at most floor(δ_p²/(δ_p²−2R²)) candidates. For δ_p²>3R² the cap is two; for δ_p²>8R²/3 it is three. More generally m points require δ_p²≤2mR²/(m−1). On a rank-r Euclidean height model the thresholds are attained by regular simplices for every m≤r+1; this is a metric sharpness statement, not an assertion that a given elliptic reduction lattice realizes them. For strict δ_p²>2R² one also has m≤r+1: all distinct centered-at-the-ball-origin vectors have negative pairwise inner product, and a linear dependence with coefficients summing to zero would give equal nonzero positive combinations from two disjoint sets whose mutual inner product is negative. Thus the points are affinely independent.

Use the minimum of this cap, the earlier volume/HNF caps, and any exact local count. As before the sum of B_p times the caps must be less than N to directly certify a safe shift. This intercepts intermediate multiplicities long before the diameter criterion reaches cap one.

## 2. Shared collisions spend one distance budget

For the same pair u_i,u_j write C_ij for the set of primes where the two candidates hit the same forbidden class. The p-parts of the denominator of x(u_i−u_j) multiply across distinct primes. Consequently
```
sum_(p in C_ij) k_p log p ≤ Q(u_i−u_j)+C_E.
```
Subtract the comparison constant only once, not once per prime. If m_(p,b) is the number of candidates in forbidden class b at p, summing yields the joint inequality
```
sum_p k_p log p * sum_b binom(m_(p,b),2)
   ≤ N * sum_i Q(u_i−u_bar) + binom(N,2) C_E.
```
The right side uses the **actual** height scatter of the candidate list, never worse than N²R²+binom(N,2)C_E. With an explicit short candidate list one can also use the stronger per-pair inequalities directly.

This gives a cheap joint veto on proposed multiplicity or coverage patterns. For a proposed total of H incidences (bad candidate × prime), list for each forbidden class at p the marginal costs 0,k_p log p,2k_p log p,…, stopping at its local cap. The minimum weighted collision cost consistent with H incidences is the sum of the H cheapest marginals: the costs in each class are nondecreasing, so the chosen list can be made an initial segment in each class. If this sum exceeds the joint height scatter bound, H incidences are impossible; H=N tests putative full coverage. For example, with only two candidates, two primes may each pass the separate cap-two test but cannot both put that same pair in a common forbidden class when (k_p log p+k_q log q)>Q(u_1−u_2)+C_E. This restriction is not visible from two independent local caps.

## Structural connections

* [Local Gram certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ramanujan-local-gram.md): the simplex cap is a Gram positivity bound on all marked vectors, not a recalibration of one edge.
* [Mordell–Weil avoidance boxes](https://github.com/eliottcassidy2000/math/blob/54d97bd0cdfb2fbc673c6d06e144b2417e9dd1aa/research/bsd-mordell-weil-box-avoidance-without-large-prime-first-fibers.md): combine triangular reach counts with metric caps and then enforce common scatter. Each deals with different information.
* [Newton gluing losses](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md): products of named finite-place losses can be charged jointly only when they belong to the same difference. This does not bound the height of the global augmented section family.
