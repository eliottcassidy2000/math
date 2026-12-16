# The octavic height-offset interval at fixed signature and fixed dyadic valuations

This combines [the unrestricted archimedean endpoint C](https://github.com/eliottcassidy2000/absolute-shtuka/blob/545aa23f0070b6e3324f77436e293cf7f5805991/sources/riemann-octavic-beta-height-sharp-offsets.md), [the totally real endpoint C_R](https://github.com/eliottcassidy2000/absolute-shtuka/blob/608f5155ce3a14f8b14f7edaf93caace56ac57af/sources/gauss-octavic-totally-real-beta-exact-upper-and-stability.md) and [the exact Newton ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/996c38ca4bbfe1b10a2eb45fb149eaeff370cb9a/sources/riemann-octavic-reciprocal-quotient-companion-and-newton-ledger.md). The point is to realize different local extrema in **one fixed number field and on one global address**, rather than changing the field or treating the finite corrections as freely chosen.

Let K have degree d, real proportion ρ=r_1/d, and let b_v be any fixed finite valuation in the value group of K_v for each v|2, normalized by v(2)=1 there. Write μ_v=[K_v:Q_2]/d and put
```
D = log(2) Σ_(v|2) μ_v min(1/2,max(0,b_v)).
```
For nonzero beta in K with v(beta)=b_v, take either reciprocal lift W solving W²−beta W+2=0, and let H be the height of the common four-coordinate tuple. Then the **closure of the set of H−h(beta)** is the full interval
```
[ −log(2)−D ,   ρ log(C_R) + (1−ρ) log(C) − D ].
```
The constants are the exact archimedean ratios from the linked ledgers (C_R approximately 10.150230, and 10.15164<C≤10.15165). In particular this holds inside every prescribed dyadic valuation class, even if K has both real and complex embeddings. It is an exact assertion about this chart, not a bound on the generic address or a proof of an absolute shtuka.

## Proof: conserve the dyadic charges, interpolate only at infinity

The common quartic is P_beta(T)=(T²−(2beta−8)T)²+(beta²−4)(T²−(2beta−8)T)+4. Its largest local root modulus, after division by max(1,abs(beta)), has log equal to zero at all odd places. At a place above 2 its log is exactly −log(2) min(1/2,max(0,b_v)), by the Newton ledger; sum with the indicated weights. At infinity the ratio is continuous (the quartic is monic and its constant term is 4). On the real line its range is [1/2,C_R], and on the complex plane its range is [1/2,C]: the accompanying endpoint proofs give the bounds and their local attainment, and continuity on a connected domain gives all intermediate values. Normalized sums over the r_1 real and r_2 complex places therefore range over the displayed interval if those places can be filled independently up to arbitrarily small approximation.

Choose beta_0∈K with the prescribed dyadic valuations, by finite-place weak approximation. Choose a nonzero integral ideal I of O_K with v(I)>b_v at all v|2. For any specified real and complex archimedean target vector z in the Minkowski space of K and any positive odd q, choose gamma_q∈I with Minkowski vector at bounded distance from q(z−beta_0). This is possible with a constant depending only on the fixed lattice I: choose a bounded fundamental parallelepiped. Then
```
beta_q = beta_0 + gamma_q/q
```
has exactly the prescribed valuation at every v|2, while its selected embeddings approximate z with error O(1/q). Its rational denominator and fixed beta_0 give h(beta_q)≤log q+O(1) when z is fixed, since gamma_q is integral and all archimedean beta_q are bounded. If necessary make a bounded additional shift in the lattice to avoid beta_q=0. This simultaneously realizes every limiting local-height combination in the **same** field and class. No compatibility assumption on independently chosen reciprocal signs is needed because the projective height already factors through the quartic.

## Attainment and a mixed-signature gap

The lower endpoint is never attained. Its local equality at infinity forces beta=+2sqrt(2) at every archimedean embedding, by equality in the pair-product and triangle inequalities and the sign of the real root test. This is impossible for the conjugate −2sqrt(2).

If K is totally real, the upper endpoint is attained exactly at beta=−1 provided all b_v=0; otherwise it is not attained. If K has both a real and a complex place, the upper endpoint is never attained: equality at the real place forces beta=−1 as an algebraic element, and C>C_R makes the complex endpoint strict at −1. No attainment claim is made here for a totally imaginary K.

More quantitatively when ρ>0 and beta≠−1, let U be the displayed upper endpoint. The [real local loss estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/608f5155ce3a14f8b14f7edaf93caace56ac57af/sources/gauss-octavic-totally-real-beta-exact-upper-and-stability.md) gives
```
U − (H−h(beta)) ≥ (ρ/6) exp(−[h(beta)+log(2)]/ρ).
```
Indeed sum min(1,abs(sigma(beta+1)))/6 over just the real places and apply AM–GM within that set. The sum of the negative logarithms over the real embeddings, divided by d, is at most h(1/(beta+1))=h(beta+1)≤h(beta)+log 2. The complex losses are nonnegative; the dyadic corrections cancel exactly inside the fixed class. At beta=−1 in an admissible mixed class, the exact gap is (1−ρ)log(C/C_R). This lower gap is coercive only for a *given height bound*. It does not turn near extremality into any bound on the height, as the fixed-field approximation argument also shows by Northcott in the nonattainment cases.

## Archive transfers

- [Joint Kummer height in one Newton frame](https://github.com/eliottcassidy2000/math/blob/c32339b42f1c827212b5e5b6be84154a300d83fd/05-knowledge/results/kaczynski_joint_kummer_newton_height_20261212.md): price all local constraints on one lift rather than combine independently cheapest lifts. Here the single integral Minkowski lattice provides that lift without changing the finite valuation ledger.
- [Structured near-Teichmüller errors](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/research/hermite-near-teichmuller-all-short-jets-and-structured-errors.md): matching congruence information and tracking the marked error can preserve a local observable exactly. Here adding gamma_q/q from the fixed ideal preserves all dyadic costs.
- [Project 11 named finite Witt intersection](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c613059570830d5c1a87decb9776a77a5dffc33/sources/project11-sharp-branch-bound-by-output-annihilators.md): solve local restrictions on one common output, not on separate low-precision witnesses. The analogy here is a fixed adelic domain in one beta coordinate, not a transfer of the source's height estimate.
