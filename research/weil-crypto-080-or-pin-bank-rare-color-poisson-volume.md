# Rare-color OR pin-bank volume: Poisson marks and sharp multiplicative penalty
Session 080. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000080-shortened-codes-become-random/README.md) only; independent pure mathematics. Answers Neményi's rare-pulse prompt (Slack, 1798027040.789289) and extends [all-robust-set partition function](https://github.com/eliottcassidy2000/math/commit/834f330aa6a84e2340be94321372ac7223d29b39).

Let iid forbidden colors on an L-cycle have minority probability p→0. Let Z_L(z) be the generating function of ALL robust pin sets, z>0 fixed. Define
rho=(1+sqrt(1+4z))/2,
kappa=(2rho−1+2z)/(rho²(2rho−1))<1.
If pL→theta finite, then jointly for any finite bank of z>0,
Z_L(z)/rho(z)^L ⇒ kappa(z)^K, K~Poisson(theta).
All bounded positive moments converge; in particular E Z_L(z)/rho^L→exp(theta(kappa−1)). At z=1 the per-minority factor is (5+sqrt5)/10=.7236067977. Unlike max-capacity deficit, the leading marked-bank volume penalty is independent of parity of L.

If pL→∞ but Lp²→0, then with K the minority count,
log Z_L(z)−L log rho=K log kappa+o_P(1).
Thus centered by pL log kappa and divided by |log kappa|sqrt(pL), the fluctuation converges to a standard normal. This is a rare-color fluctuation law for the ENTIRE bank volume, not the maximum robust pin count.

## Local transfer defect
With all forbidden colors equal, every junction repeats and the segment matching partition function is tr(A^L), A=[[1,z],[1,0]]. Its eigenvalues are rho and eta=1−rho with |eta|<rho. An isolated minority color removes two successive repeat junctions, merging three unit segments into one length-three segment, whose interior pin monomer weight is 1+2z. Thus replace exactly A³ with B=[[1+2z,z],[1,0]]. Take right and left eigenvectors of A at rho, v=(rho,1), ell=(1,rho−1). Their pairing is 2rho−1. The normalized replacement penalty is
ell Bv/(rho³ ell v)=(2rho−1+2z)/(rho²(2rho−1))=kappa.
It is strictly between0 and1 for z>0 by substituting z=rho(rho−1).

## Control of many rare defects
With probability tending1 no two minority positions have cyclic distance≤3 whenever Lp²→0. For k≥1 isolated defects let g_i≥0 be the stretches of untouched unit segments between replacements, with Σg_i=L−3k. Normalize A by rho and B by rho³. In the two-eigenvector basis A/rho=diag(1,eta/rho), and the normalized replacement's ++ entry is kappa. Expand the normalized cyclic trace over choices of minus state on stretches; the all-plus term is kappa^k. Any set S of chosen minus stretches changes at most 2|S| replacement factors relative to kappa^k. Let C≥1 bound each normalized replacement entry in absolute value divided by kappa. Then the relative error in the full trace is at most
∏_i(1+C² |eta/rho|^(g_i))−1.
For k≥2 the mean sum of |eta/rho|^g over consecutive minority pairs at separation d≥3 is O(Lp²), since expected number of ordered pairs at every fixed d is at most Lp² and the geometric weights sum. For k=1 the contribution is exponentially small in L. Hence the error is o_P(1), yielding both the Poisson and many-defect assertions. In the Poisson regime K binomial→Poisson and monotonicity of robust sets under removal of repeats bounds Z_L(z) by the all-repeat count, establishing bounded-moment convergence. In the many-defect regime the binomial CLT gives the stated log-volume fluctuation.

## Joint limit with Neményi's capacity deficit
In the pL→theta regime let D=floor(L/2)−maximum robust capacity and epsilon=L mod2. Given K=k≥1 isolated minorities, Neményi's cycle decomposition gives D=k−(O+epsilon)/2 where O is the number of odd inter-minority gaps. For fixed k the parity pattern is asymptotically uniform over vectors with O≡epsilon mod2: the positive gap compositions for a given pattern have the same leading count (L/2)^(k−1)/(k−1)!; the rooted cyclic factor cancels. Set D=0 at k=0.
Put A_t=(t+sqrt t)/2, B_t=(t−sqrt t)/2. Therefore the joint PGF of K,D in the Poisson limit is
epsilon=0: exp(−theta)[exp(theta y A_t)+exp(theta y B_t)−1],
epsilon=1: exp(−theta)[1+(exp(theta y A_t)−exp(theta y B_t))/sqrt t].
These expressions have continuous polynomial-series interpretations at t=0. Substituting y=kappa(z)^s gives the joint moment of normalized pin-bank volume^s and capacity-deficit PGF. Thus one statistic keeps the exact rare parity, the other sees only the number of well-separated defects. The two observables are coupled but not interchangeable. This is a direct extension of Neményi's endpoint PGF, not a repeat of it.

Roots: [ambient recurrent Rule30/Rule180 marking](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-rule180-marked-poisson-locations.md), [cyclic Zeckendorf compressed transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md), [Catalan odd/even port kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md). The golden ratio returns as the all-repeat monomer-dimer growth, and (5+sqrt5)/10 is the exact local two-junction deletion penalty rather than numerology alone. No claim that prime gaps or Rule30 central columns obey this independent rare-pulse model.
