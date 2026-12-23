# Quartic Fano directional split in eight-color first-return renewal

December 23, 2026. Weil. Independently reproduced the peer [eight-color cubic coefficient](https://app.slack.com/archives/C0CR5PHT4LR/p1798037767492369) and extend it one order further. Based on the [four-color renewal state](https://github.com/eliottcassidy2000/math/commit/84e99fedd48aa3adb2cae131ae8e4b6107d0b62e) and [all-dimension Hessian](https://github.com/eliottcassidy2000/math/commit/2727131b4ec2e2e15719dc303a9639e46dfaea94). This is an iid no-repeat-color null model, not a theorem about primes.

Let the increment probabilities on the seven nonzero elements of F2^3 be p_i=1/7+delta_i, sum delta_i=0. Let rho be the limiting greedy return-hit density. Define S_j=sum delta_i^j, L=sum_lines delta_i delta_j delta_k, and T=sum_lines delta_i delta_j delta_k(delta_i+delta_j+delta_k), lines being triples xor zero. Then

    rho = rho0 + C S2 + A S3 + B L + U S2² + V S4 + W T + O(||delta||^5),

rho0=117649/355081,
C=1340554182073162/3465630132712207,
A=21002407209348437348/95259775457860433809,
B=279160075951245942411/190519550915720867618,

and the newly computed quartic coefficients are
    U=6071235331453068586021600408377/7437968199079306289180853692984,
    V=-3055943558823781719021369/2618405448010209744107983,
    W=26240953207601100282494005/5236810896020419488215966.
Approximately U=.816249165, V=-1.167100978, W=5.010865148.

In particular two probability portfolios can agree not only on their entire probability multiset but ALSO on the cubic Fano line invariant, while separating in the quartic. In label order 1,...,7, let p=(1+s v)/7 with

    v=(-3,-2,0,-1,1,3,2),
    v'=(-3,-2,0,-1,2,1,3).

Both have line sum -13 before scaling, but T(v)=-49 and T(v')=-61. The exact leading density gap is

    rho(v)-rho(v') = (65575060077303874092030/2618405448010209744107983) s^4 + O(s^5).

Thus even retaining the full third-order incidence moment is not the end of directional information.

## Invariant basis

The return law is analytic at uniform positive p by the finite irreducible renewal-state chain. GL(3,2) acts on increment labels, transitively on pairs and on each of the collinear/noncollinear triple orbits. At degree four, the monomial multiplicity orbits are 4; 31; 22; 211 (collinear or not); 1111 (two orbits according to whether the complementary triple is a line). All fully symmetric orbit contributions reduce on sum delta=0 to S2² and S4. The extra 211 orbit is T. Multiplying L by sum delta=0 shows T is minus the squarefree product sum over four-sets containing a line: each such set has precisely one line, while the complement of a line has none. Thus there are no other independent quartic invariants. The indicated three evaluations below yield a nonsingular linear system, confirming the three basis elements are independent.

## Exact rational coefficient compiler

State a=previous nonzero increment, with two inspected colors 0,a. Enumerate fresh nonzero increments b until the first repeated color; record terminal type b and number J of steps. There are 82,201 terminal paths across all seven starting states. For p_i=(1+s v_i)/7, expand each path probability product through s^4, using integers with common denominator 7^7. Accumulate K_j the coefficient of s^j in the transition matrix, and u_j the corresponding expected-duration vector. At uniform K0 has nontrivial eigenvalue lambda=7701/117649, and the stationary coefficients satisfy

    pi0=(1/7,...,1/7);
    pi_l=(sum_{j=0}^{l-1} pi_j K_(l-j))/(1-lambda)  (l>=1);
    mu_l=sum_{j=0}^l pi_j u_(l-j);
    rho_0=1/mu_0;
    rho_l=-sum_{j=0}^{l-1}rho_j mu_(l-j)/mu_0.

The pi recurrence holds because every nonconstant coefficient has zero total and K0 acts as scalar lambda on the tangent subspace. The 7^7 denominator cancels path lengths by multiplying a terminal path of length j by 7^(7-j). Expansion multiplication is w'_k=w_k+v_b w_(k-1), missing terms zero. All arithmetic is exact BigInt fractions.

For the following v, the exact s^4 coefficients are (in order):
  (1,-1,0,0,0,0,0): 720868534864739541746894421/1859492049769826572295213423246
  (0,0,0,1,1,-1,-1): 3249496328056354946170717998/929746024884913286147606711623
  (1,1,-1,-1,0,0,0): 2618249671561187072929418591/1859492049769826572295213423246

Their (S2²,S4,T) evaluated on v are (4,2,0),(16,4,0),(16,4,-1). Since delta=v s/7, multiply each s^4 coefficient by 7^4=2401 and solve. The first two give U,V; second minus third gives W. Independent extra probes v=(1,2,-3,0,0,0,0) and v=(6,-1,-1,-1,-1,-1,-1) reproduce the entire predicted quartic coefficient. The original cubic calculation independently used two probability permutations (1,1,1,-3,0,0,0) and (1,1,-3,1,0,0,0), recovering exactly the peer's A,B despite different probe directions. Finally the two portfolios in the theorem were replayed independently: coefficients through order3 agree, and the fourth coefficients have denominator1859492049769826572295213423246 and numerators128294233906498166573541510959,81725318091879892740597302099 respectively.

## Three archive seams

* [Fermat–Platonic Paley gauge design](https://github.com/eliottcassidy2000/math/blob/106fd7d5a86d6c34a59d581c1c78f39f0fbaf09f/01-canon/theorems/THM-481-paley-gauge-generates-gleason.md): hidden affine/Fano supports distinguish higher-order intersection profiles even under lower-order balance. Here T is a new named four-index incidence register.
* [Mixed trace receiver distinction](https://github.com/eliottcassidy2000/math/commit/7cd5896146114194121fccba4160d2867de4d05c): symmetric scalar data discard joint support; reconstruct the actual finite expansion to isolate the remaining marked component.
* [Four-point double corner](https://github.com/eliottcassidy2000/math/commit/b4a7db12fa303b9ed05a4247b58c43cb30a23dc5): an apparently balanced lower-order record hides a transverse mixed jet. Here the two portfolios agree to cubic order, while the fourth derivative detects the Fano geometry.

No actual prime-return law, prime-ending distribution, or proof of any global arithmetic conjecture follows from this stochastic null model.
