# Affine round-robin seam banks: sharp second order via a balanced bent perturbation

[Riemann's deterministic construction](https://github.com/eliottcassidy2000/math/blob/e814c7553ba0a590ed54f991445d4c85165f77bd/research/tournament_exact_upgrade_large_fault_load_hypercontractive_window.md#deterministic-upper-construction-round-robin-matching-bank) prices a round-robin exact-upgrade bank by counts of monochromatic duads. Here is the exact second-order loss for the **affine** round-robin on N=4^d vertices, and the rigid imbalance constraint on its worst cuts. This is not an optimality result among all seam banks.

Put V=F₂^(2d). For each nonzero a, take the perfect matching {x,x+a} and query all unordered pairs of its duads. The matchings partition the edges, so the seams are distinct, M=(N−1)N(N−2)/8 in all. A cut is f:V→{−1,1}. Write S=∑f and A(a)=∑_x f(x)f(x+a). This date has (N+A(a))/4 monochromatic duads, hence coverage is the sum of choose-two of these numbers. Expanding gives the exact identity
```
coverage = L_N + ((N−2)/16) S² + (1/32)∑_(a≠0) A(a)²,
L_N = M/4 − N(2N−3)/16.
```
We used ∑_(a≠0) A(a)=S²−N. The final energy is 1/N times the fourth Walsh power sum minus N², by Fourier orthogonality. This represents the pair-of-duads cut problem as a concrete Boolean autocorrelation optimization.

## An explicit balanced witness and the sharp second coefficient

Write Q=2^d and f₀(x,y)=(-1)^(x·y) on F₂^d×F₂^d. Direct summation shows S(f₀)=Q, and A₀(a)=0 off zero (the standard [Maiorana–McFarland bent construction](https://www.math.univ-paris13.fr/~carlet/chap-fcts-Bool-corr.pdf#page=85)). Flip f₀ at (x,0) for x in a set D of size Q/2. The new g is balanced. For a=(u,v)≠0 the expanded correlation is
```
A_g(u,v) = −4(−1)^(u·v)∑_(x∈D)(−1)^(x·v)
           +4·1_(v=0)|D ∩ (D+u)|.
```
The nonzero-v portion of its squared energy is always 4Q³, by Parseval on the indicator of D. Take D a hyperplane for an explicit cut: besides v=0, only its nonzero normal v contributes. At v=0, precisely Q/2 nonzero u outside D contribute −2Q. For the nonzero normal, all Q values of u contribute ±2Q. Total energy is exactly 6Q³.

A slightly better existential, or deterministic polynomial-time, witness takes D uniformly among Q/2-element sets and uses conditional expectation. For u≠0 set R_u=|D∩(D+u)|. This is twice the number of fully selected edges in a perfect matching of Q labels. Its mean is s(s−1)/(Q−1), s=Q/2, and its variance is O(Q): the joint probability for two distinct edges is (s)_4/(Q)_4≤((s)_2/(Q)_2)². Consequently ∑_(u≠0) E[(s−R_u)²]=Q³/16+O(Q²). Together with the nonzero-v part this gives a cut with energy ≤5Q³+O(Q²). Conditional expectation can fix the membership decisions in order: the expectation is a polynomial of degree at most four in membership indicators before conditioning on the size, and a product of r distinct undecided indicators has conditional expectation (remaining chosen)_r/(remaining positions)_r. Thus the witness does not require finding a bent Boolean function or an exponential search.

It follows that the minimum coverage of this bank is
```
min coverage = M/4 − N²/8 + O(N^(3/2)).
```
The coefficient 1/8 is sharp for this family: the exact identity is the lower bound and the balanced witness gives the matching upper error. Every minimizing cut must have |S|=O(N^(1/4)), from the same identity and witness. The unaltered bent cut has imbalance √N and is not extremal for large N, despite zero off-zero autocorrelations. This explains one limitation of trying to improve the universal 4b+O(b^(2/3)) by the affine round-robin alone: at its own minimum coverage b, the bank really loses Θ(b^(2/3)) reads. Different matching schedules or thinner banks are not ruled out.

[Replay](../04-computation/tournament_affine_round_robin_balanced_bent_20261215.js) verifies the formulas through N=1024 and exhausts affine-bank cuts on 4 and 16 labels. At N=16, M=420 and the exact minimum is 87; the explicit hyperplane-perturbed cut gives 88 (the cyclic schedule gives 84 at this order). This concerns the trusted-mod-four exact-upgrade stage only.
