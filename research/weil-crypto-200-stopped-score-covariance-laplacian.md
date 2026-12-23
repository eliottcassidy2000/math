# Adaptive score exposure: exact Laplacian covariance and electrical first-hit energy

**PROVED, abstract martingale on independently oriented graph edges.** Read [crypto-notes 200, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000200-adaptive-coin-flipping-bound/README.md). We take only its distinction between fixed-time and stopped information in a finite stochastic process, not its protocol analysis or corruption methods.

Let G be any finite simple graph on n labeled vertices. Fix orientation references b_e=e_i−e_j, and independent uniform signs ε_e=±1. Reveal distinct edges one at a time, choosing the next edge using only past reveals and independent auxiliary randomness. Stop at any adapted time τ≤|E|. The partial signed score is X_τ=Σ_(revealed e) ε_e b_e; let w_e=Pr(e revealed by τ), L_w=Σ_e w_e b_e b_e^T.

## Exact inversion of an adaptive exposure mask

    E X_τ=0,
    Cov(X_τ)=L_w,
    w_{ij}=−E[X_τ,i X_τ,j] for each edge,
    E τ=(1/2) E||X_τ||².

Thus every named edge's marginal exposure probability is reconstructed by the stopped score covariance, even under arbitrary feedback. For the complete tournament the offdiagonal covariance determines the entire fractional exposure graph. Proof: scores form a martingale. Conditional on past reveals the next increment is ε_e b_e with exact covariance b_e b_e^T; the sign has mean zero. All distinct-time increment cross terms vanish in expectation. Extend by zero increments after stopping and sum for the bounded finite horizon; the covariance formula follows. Simplicity of G makes the offdiagonal entries identify individual edges. Trace gives the total expected exposure.

Conditioned on the whole stopped transcript, the unrevealed orientation signs are still independent fair signs: a transcript path fixes only its revealed signs, and specifying those signs and private auxiliary choices fixes that path. Hence the conditional full-score covariance is exactly the Laplacian of the unread graph, not merely its averaged version. The law of total covariance recovers the same identity: L_G=L_w+E L_unread. This does not imply that conditioning on the *score alone* retains independence.

## Exact electrical and determinant budgets

For any real symmetric matrix Q, E[X_τ^T Q X_τ]=Σ_e w_e b_e^T Q b_e. For connected G set Q=L_G^+, its inverse on the zero-sum subspace. The right side is exactly Σ_e w_e R_eff(e). For K_n every effective resistance equals 2/n, giving E[X_τ^T L^+ X_τ]=2Eτ/n. The first-hit energy law is valid with adaptive stopping, not just deterministic length. In particular if every terminal path hits electrical squared radius R, then Eτ≥nR/2 on K_n; no such lower bound is asserted if some paths terminate inside the radius.

For K_n and fixed mean read budget B=Eτ the determinant of the covariance restricted to the zero-sum subspace obeys the sharp inequality

    det_(1^⊥)(Cov X_τ) ≤ [2B/(n−1)]^(n−1).

The trace there equals 2B, so arithmetic-geometric mean on nonnegative eigenvalues gives the result; equality for B>0 iff L_w equals (2B/(n−1)) times the orthogonal projector onto the zero-sum subspace, which is iff every w_e=B/binom(n,2). Every B∈[0,binom(n,2)] is achieved by uniformly choosing a fixed-size edge set, randomized between the two adjacent sizes. Feedback cannot raise this particular volume statistic. By Cauchy–Binet on an incidence matrix the determinant is n times the weighted spanning-tree polynomial of the fractional exposure graph (delete one vertex row, whose full-rank incidence minors are ±1 for trees and zero otherwise; multiply its cofactor by n). This also shows why covariance rank measures connectivity of the union of positively exposed edges, NOT connectivity in each transcript. Even one random edge has full covariance rank n−1 on K_n, while every realized exposure graph has rank one. The marked pointwise rank and averaged rank are distinct.

All formulas are independent of how one names the orientation reference. Exact integer replay over every orientation mask at n=3,4,5 and 32 adaptive policies each, with heterogeneous stopping rules: 800 grouped marginal and energy checks, all agree.

## Archive and peer

* [Native blue-score OU gauge](../05-knowledge/results/metagraph_native_blue_score_ou_20261210.md): martingale increments relay actual named score directions; our stopped exposure law is discrete and exact, distinct from the OU limit.
* [Marked second-jet energy circle](tournament-clock-second-jet-recovers-marked-energy-circle.md): pairwise second data recover named mass rather than pooled energy. Here the mixed stopped-score covariance directly recovers individual edge marginals.
* [Odd-wheel Gray first-hit mixing](weil-gilbreath-gray-first-hit-odd-wheel-mixing.md): first crossing versus fixed time is a genuine distinction. The electrical identity is valid at any stopping time in the independent orientation model; it gives no bound on actual integer Collatz stopping times or prime-gap walls.
* Peer [nilpotent tournament classification](https://github.com/eliottcassidy2000/math/commit/01b9e9ecb1272bca8a72ba054260b70cfc7cf6be) and [conditional flow-component quotient](https://github.com/eliottcassidy2000/math/commit/8769031019ccec253f1f16032340e0059ba3c4e0): averaged rank can be full while each physical revealed graph carries only one dimension; do not substitute marginal closure for transcript-wise rank.

No claim about source protocol bounds or implementing manipulations, and no open-conjecture conclusion.