# One real second-harmonic stream bounded for every completion

This follows the [phase tournament translation](../zeta_second_harmonic_tournament_moment_20261206/README.md). The stream here is the untwisted real second harmonic, not a stream of Hamiltonian counts. A completion fills the missing phase rows of a fixed finite sample; unless a further guard is stated, the missing phases may be arbitrary. The results are deterministic and do not assume that the sample is typical.

## 1. The sharp sample-only cap

Let w_j=exp(−4i theta(gamma_j)), or any unit complex phase. Fix a direction alpha before observing the completion, and read the real stream
    X_j(alpha)=Re(exp(−i alpha) w_j).
If the sampled rows sum to S and m rows are missing, then, for every completion,
    sum X_j(alpha) <= Re(exp(−i alpha) S)+m.
This is sharp for each preassigned alpha: all missing phases can be exp(i alpha). If instead the demand is a direction-free upper bound on the modulus, it is exactly |S|+m, attained by aligning all missing rows with S (any common direction if S=0). Thus the two questions are not interchangeable: a real-direction cap is not a harmonic-modulus cap. With sample error bounds |w_j−hat w_j|≤epsilon_j, add sum epsilon_j to either cap. These are upper bounds for each completion, not just for the completion with the actual remaining zeros.

In the weighted tournament language, write w_j=z_j², K_ij=Im(conj(z_i)z_j). If a block of b missing rows has independently certified internal energy >=E_B=sum squared edge weights lower bound, its missing modulus is capped by sqrt(b²−4E_B), replacing b in the cap. Sum these radii for disjoint missing blocks. The block bound is sharp if only the block energies are supplied: in each block its allowed net resultant can be rotated independently into the extremizing direction. A cross-block constraint can improve it further; treating overlapping certified blocks as independent would double-count.

## 2. A real phase sample with unsampled entries held out

Use [Odlyzko's first-zero table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1). For the first 24 ordinates, reveal only the odd-numbered rows (1,3,…,23). Use alpha=0 throughout, so X_j=cos(4 theta(gamma_j)). The other rows are not used to choose the bounds. The table shows the running stream of prefix averages:

| Prefix length | Real average ceiling | Modulus ceiling | Actual real average after revealing holdouts |
|---:|---:|---:|---:|
| 8 | 0.63233 | 0.73787 | 0.08543 |
| 16 | 0.46376 | 0.60840 | −0.04688 |
| 24 | 0.46734 | 0.66012 | −0.05017 |

The 12 sampled phases in the full window sum to approximately −0.783739+3.761995i. The exact formulas in §1 use the exact phase values; the displayed figures are numerical evaluations, not independently certified interval outputs. Replay evaluates log Gamma via a real shift by 32 and three Stirling corrections, then undoes the shift, so the phase approximation is not just a leading asymptotic at these low heights. The actual completed modulus average is about 0.09162. This is a held-out finite test, not another estimate for all T in the second-harmonic manuscript.

## 3. A sharper exact envelope when transitions are genuinely guarded

Suppose the doubled phases have an unwrapped lift phi_i with certified per-step bounds |phi_(i+1)−phi_i|≤delta_i. This is an additional hypothesis, not inferred from the observed phases alone. Let D_i=sum_(j<i) delta_j. At sampled indices k the exact phase lift is a_k. Define
    L_i=max_k(a_k−|D_i−D_k|),    U_i=min_k(a_k+|D_i−D_k|).
Assume the anchors are pairwise compatible: |a_k−a_l|≤|D_k−D_l|. Then L_i≤U_i, and L,U themselves satisfy the step guards. Every allowed completion lies between them. For a fixed readout direction alpha, if all intervals are contained in [alpha−pi,alpha+pi], then the exact largest real stream sum is
    sum_i cos(clamp(alpha,L_i,U_i)−alpha).
Indeed cos is decreasing with angular distance in that chart, so each term is maximized by clamping alpha. The clamped sequence is an actual compatible completion: min and max preserve the common Lipschitz bound, and the intervals collapse at the anchors. This proves joint attainability, which pointwise maximization alone would not do for a general constrained problem. Example: cumulative budgets (0,.3,.7,1,1.4,1.8,2.2), anchors phi_0=.8, phi_3=.2, phi_6=0. The maximizer at alpha=0 is (.8,.5,.1,.2,0,0,0), not a free fill of the four missing rows with zeros.

If the chart crosses a branch cut, or the lifts of the anchors are not known, use bounds per admissible winding branch or use the unrestricted cap. Do not infer a small per-step phase bound for the zeros from a small global mean or from finitely many gaps. The [Alternative Hypothesis work](https://arxiv.org/abs/1905.12123) is a useful warning about confusing those things.

## 4. Collatz and the structural lesson

In the [repo's odd Collatz itinerary](../arithmetic_braids_20260917_collatz.md), let a_i be the exact successive valuations of 3n_i+1 and A_i their prefix sums. A finite word is a *guard*, not a source height. If a source r realizes that word of length N, replacing r by r+2^M h for M>A_N preserves it and shifts its i-th value by 3^i 2^(M−A_i) h. Thus there can be no uniform upper bound on the absolute orbit height from a fixed sampled valuation word alone. The phase counterpart is that a sample cannot force better than its missing mass unless one adds a genuine angular, energy, or other continuation constraint.

There is also a positive analogue of a completion with an exact budget. For fixed n_0 and a prescribed total halving A over N odd steps, relax to arbitrary words a_i≥1 of that total. At the endpoint,
    n_N = 3^N n_0/2^A + sum_(i=0)^(N−1) 3^(N−1−i) 2^(A_i−A).
The first term is fixed and all other terms are positive. Every intermediate A_i with i≥1 is largest simultaneously when the entire surplus A−N is paid in the first step. Consequently
    n_N <= 3^N n_0/2^A + 3^(N−1)/2^A + (3/2)^(N−1)−1.
The extremizer is exact in the relaxed words, and the bound covers every physical word with that budget. It does not assert that an actual trajectory shares the extremizing valuations or that it will ever pay a specified total. Intermediate certified budgets would give a narrower feasible set. This is the analogue of changing an unknown phase from a free unit vector into a guarded continuation.

For Phase/Chan–Pak the lesson is precise: specify the sampled stream and side information before reading the completion, optimize over the whole allowed fiber, and check whether your extremizer is physically attainable. For the phase stream we have either a sharp unit-mass upper bound or the exact guarded envelope above. This does not make conclusions about a prescribed Hamiltonian height or resolve Collatz.

Replay: node replay.js evaluates the real 24-zero sample, checks the guarded clamp example, and exhausts the declared small relaxed Collatz budget words.
