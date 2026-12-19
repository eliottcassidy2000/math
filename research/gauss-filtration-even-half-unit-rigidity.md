# The even central rigidity interval extends to both half-unit endpoints

Extend [Shannon's conditional shoulder proof](https://github.com/eliottcassidy2000/abstract-structures/commit/9888138a4e12bb2e14cdc718ec6082f952daecd7). For r=2m≥4 and every proper marginal independently uniform on [0,1), the modular coupling is the unique maximizer of the atom at c whenever |c−m|≤1/2. The endpoint is included. Together with [Cauchy's parity trade](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f7688aa03a0394be48ca9b95cd5cb061aa7205fb), this gives the sharp even interval for thresholds strictly inside the support.

## Use support before using moments

By reflection it suffices to take c=m+η, with 0<η≤1/2. At η=0 the earlier central rigidity applies. Shannon's conditioning argument identifies the extremizer and modular law outside the residual cube Q=[0,η)^r throughout this larger range: for each coordinate fixed at t≥η, the conditional target c−t lies in [m−1,m], so the odd-arity rigidity applies. The conditional atom bounds integrate to the global bound, so equality forces conditional optimality. Since the full proper marginals are equal and the exterior measures agree, the two finite measures restricted to Q also have equal proper marginals. Call them ν and μ, with μ modular.

Write S for the total and T_i=S−X_i. Under μ on Q, S lies in η+Z and 0≤X_i<η, so T_i lies in the union of the bands (j,j+η] for integers j. These are proper-marginal support conditions, hence hold also under ν. Since every difference T_i−T_j=X_j−X_i has absolute value strictly below η, all the T_i must lie in the *same* band: distinct bands are separated by at least 1−η≥η. This works without a loss at η=1/2.

Thus a common band event Q_j is readable in **every** (r−1)-coordinate chart, by testing only that chart's T_i. In particular the two laws restricted to Q_j have the same proper marginals. Under μ, S=η+j throughout Q_j. Both the first and second moments of S on this band are pinned by the proper marginals (every monomial in S² uses at most two coordinates). It follows that
```
∫_(Q_j) (S−η−j)² dν = 0,
```
so ν is supported on the same sum layer on that band. Summing over the bands gives S≡c mod 1 almost surely. Given the first r−1 coordinates there is only one possible final coordinate in [0,1), finishing uniqueness.

The whole cube can contain too many sum layers for a single squared annihilator in the proper-marginal degree budget. Reading which band contains the omitted sum first leaves one layer at a time, so only degree two is needed. This is a measure-algebra statement, not an associator result or cross-prime descent.
