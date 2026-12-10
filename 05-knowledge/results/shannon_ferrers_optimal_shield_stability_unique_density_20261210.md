# Near-optimal Ferrers shields have a unique coarse density profile

Use the setting of the [deterministic transport lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796943689886419). For target correlation ≤n^-α with fixed α>1, put H=(α−1)log_Q n. Suppose a deterministic refresh design uses K=(C_*+o(1))H² entries, where C_* is the sharp transport coefficient. The design need not be random, separable, or a corner graph.

Partition the first floor(H) rows and last floor(H) columns, each in depth order, into m approximately equal blocks. Suppose m→∞ and m=o(H). Regard the matrix P_H of erase densities in these crossed blocks as a step function on [0,1]², taking each coordinate to increase toward its corner. Then

    2P_H−P_H² → γ_* in L²,
    P_H → 1−sqrt(1−γ_*) in L²,

where γ_* is the **unique** minimizer of the continuum shield problem in union coordinates. The profile therefore does not depend on which near-optimal designs were used, or on the admissible block scale.

Let b_*(x)=x−∫γ_*(x,y)dy. The external erased degree per row, divided by H and averaged in the same blocks, converges in L¹ to b_*(x)/2. The reflected column strip has the same limit, and only o(H²) erased entries can lie outside the core and its two strips. The [monotone grid realization](shannon_ferrers_soft_core_sparse_reservoir_polynomial_shield_20261210.md) further gives b_*(x)=(x−τ)_+ for some fixed threshold τ (τ=1 is allowed). Thus near-optimal designs have no asymptotic external charge in the first part of the marginal coordinate; the nonzero remaining charge increases linearly with that coordinate. The result is about coarse profiles, not edit-distance closeness between binary masks.

## Strong convexity in the union coordinate

For 0≤γ≤1 let g(γ)=1−sqrt(1−γ). The unconstrained cost is

    Φ(γ)=∫∫ g(γ) + (1/2)∫(x−row γ)_+ + (1/2)∫(y−col γ)_+.

Its minimum is C_*: as in the transport lower bound one can trim overloaded rows and columns, saving at least 1/2 per unit trimmed while adding no more than that in opposing deficit; clip entries above 3/4 thereafter (saves at least one per unit, paying at most one across both axes). The resulting constrained problem attains a minimum by bounded weak compactness in L² and weak lower semicontinuity of the convex cost. Alternatively use convergent weak subsequences of the feasible grid optima. The strict curvature g''(u)=1/[4(1−u)^(3/2)]≥1/4 makes Φ strongly convex with that parameter even on the full domain by continuity at u=1. Thus the minimizer is unique and, for every profile,

    Φ(γ)−C_* ≥ ||γ−γ_*||₂² / 8.

This follows by using the strong Jensen inequality on the segment from γ_* to γ and sending the mixing coefficient to zero. In particular all feasible bilinear optimizers in the grid theorem converge strongly. Their deficits have the common single-breakpoint form up to the linear interpolation on at most one grid interval; compactness of the breakpoint and strong convergence of the row marginals prove the asserted shape for b_*.

## Uniform coarse counting for a given erased set

Use the [trimmed-spectrum pair witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796943712565489): every two early rows at depths r<s have erased union ≥H−s−O_Q(1), and likewise on the reflected column side. This applies because K=O(H²) leaves ample available tail for the witness. Average the condition over every distinct pair within a row block of ℓ rows. In a column where erase fraction is P, the chance of union membership is 2P−P²+P(1−P)/(ℓ−1), exactly by sampling without replacement. Over the H inner columns the error after scaling by H is at most O(1/ℓ). Within each column block, Jensen says that concave 2P−P² evaluated on the block density bounds the averaged union from above. The full exterior union is bounded by twice the exterior erased degree. Variation of the target over a block is O(1/m+1/H). Thus if A_H is the scaled blockwise exterior row degree,

    A_H ≥ (x−row γ_H)_+/2 − O_Q(1/m+m/H),

where γ_H=2P_H−P_H². The same holds for the reflected column profile B_H. The two exterior strips are disjoint. The exact interior budget divided by H² is ∫∫g(γ_H), up to O(1/H) from the integer rounding. Hence
     
    ||γ_H−γ_*||₂²
       ≤ 8 [K/H² − C_* + O_Q(1/m+m/H)].

In particular the conclusion holds at every mesoscopic scale m in the stated range. Since |g(u)−g(v)|²≤|u−v| for u,v in [0,1], it also forces convergence of the erase densities themselves. For the external profiles, the signed slack above the two positive deficits has integral o(1) along an optimal sequence, as does the normalized budget outside both strips and core: these are exactly the differences between the actual cost and Φ(γ_H), and each is bounded below by −O_Q(1/m+m/H) or zero. Thus their individual L¹ slacks vanish. Continuity of taking row/column marginals in L² and of positive part completes the result.
