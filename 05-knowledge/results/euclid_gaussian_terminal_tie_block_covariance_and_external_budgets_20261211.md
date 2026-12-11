# Independent tie blocks and an external-budget effect

A corollary of [the terminal hub Gaussian limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797000609036259), taking that saddle/CLT as input. Fix h hubs and positive return budgets ℓ_i. Let the positive saddle s_i solve s_i²+C s_i=ℓ_i+h, C=Σ 1/s_i. The O(1) centered complete-graph hub edge currents have precision I+BᵀDB, with B the hub incidence matrix and D=diag(1/(ℓ_i+s_i²)). Different budget classes have asymptotically deterministic inter-class orientation, from larger budget to smaller.

**Exact soft laws inside the ties.** Separate the edge coordinates within each equal-budget block, discarding the inter-block coordinates. For a block of size m and common (ℓ,s), their marginal covariance is
```
I − B_mᵀB_m/(ℓ+s²+h).
```
Further, the intra-block Gaussian vectors of distinct tie blocks are mutually independent. In particular the limiting sign tournament is an ordered join of *independent* soft-circulation tournaments, with parameters α=m/(ℓ+s²+h), not universally the all-hub value h/(2ℓ+h).

Proof: Woodbury gives the edge covariance I−Bᵀ(D⁻¹+L(K_h))⁻¹B. A column on an intra-block edge lies in that block's vertex subspace of zero sum. This is an eigenspace of D⁻¹+L(K_h) of eigenvalue ℓ+s²+h; the corresponding spaces for distinct blocks are orthogonal. The column calculation gives both claims. Intra-block leading currents are zero by same-budget symmetry, so signs use those centered limits.

**External return budgets weaken internal suppression.** Fix a particular tie class of m vertices with common budget ℓ, and increase any budget outside it, preserving class membership. The scalar equation for C is the fixed point
```
C = Σ_i [ C+sqrt(C²+4(ℓ_i+h)) ]/[2(ℓ_i+h)].
```
The right side is strictly increasing in C with derivative at most Σ_i 1/(ℓ_i+h)<1, and strictly decreases with respect to any ℓ_i. Increasing an outside budget lowers C, increases the fixed class's s, and strictly lowers its suppression parameter α. In the iterated limit where all outsider budgets go to infinity after taking the original graph-size limit, C→m/s, so s²→ℓ+h−m and α→m/(2ℓ+2h−m). For a two-hub tie budget 2 in a three-hub system, third budgets 5, 50 and 5000 give α≈0.275102, 0.258065 and 0.250771, approaching 1/4.

Thus outsider constraints can tune the strength of the tie block without creating any residual dependence between different ties. This is not a new proof of the upstream terminal saddle or a uniform theorem in growing hub count.
