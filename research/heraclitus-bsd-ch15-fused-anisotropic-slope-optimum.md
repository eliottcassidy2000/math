# The weighted Chapter 15 optimum after fusing the precision charges

Start from the [direct Chapter 15 ideal certificate](https://github.com/eliottcassidy2000/math/blob/454fcaa16982cbea5543211d067387c8136446a8/research/heraclitus-bsd-ch15-fused-kernel-certificate-one-precision-charge.md) and the [published-text parameter optimization with a separate marker](https://github.com/eliottcassidy2000/math/blob/a8bf61252a9df45fadfc1fbde427e7a58743c481/research/riemann-bsd-chapter15-optimal-anisotropic-credit.md). Their combination can keep the chapter's **original** 0.03n bracket depth and still improve the optimized leading coefficient from 1.2005 rho/n to

    (12005/6004) rho/n ≈ 1.9995003 rho/n.

This result uses the ordinary local proof, then **conditionally** the corresponding transferred block kernel and slope inequalities. It neither weakens Chapter 14's hypothesis nor verifies the arithmetic rank argument independently.

## The actual substituted budgets

In [Lemma 15.6](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61260-L61296) the aligned thickness is e_w=floor(10^−5 w). In [Lemma 15.7](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61300-L61359) put J'=(f,u,v^q), so Phi_q lies in (q)+J'. A common bracket-and-diagonal kernel is killed once the counts spend either the reduction budget rho K or the total nonprecision budget

    y_q K = (0.03 n + e_n + e_(qn)/q) K ≤ y K,
    y = 0.03002 n = (1501/50000)n.

At the internal scale K, an escaping term from q^a Phi_q^b replaced delta of its b factors by q. Necessarily a+delta<rho K+O(1) and b−delta<yK+O(1). For positive weight intercepts U≤V this gives

    a/U + b/V
      = (a+delta)/U + (b−delta)/V + delta(1/V−1/U)
      ≤ (a+delta)/U + (b−delta)/V.

Thus the copy of q from the field marker cannot charge more than a direct q factor. This is the relevant difference from pricing a separate 0.05n marker after reduction. In the reverse region U≥V, an escaping term can buy all its q depth out of Phi, so the termwise constraint is instead governed by (rho+y)/V; there is no cheaper leading product there. These sharp envelope statements are about the formal monomial certificate with independent generators.

## Optimize with width and rounding included

At prime q take L_q=ceil(cq), form degree h and weighted auxiliary intercepts U_q=ceil(4h rho/L_q), V_q=ceil(4h y/L_q), with arbitrarily small positive fixed margins if wanted. Since rho<10^−4 and y≥0.03n, we have U_q≤V_q. For auxiliary exponent L_qK/(2h), an escaping term would spend less than half its weight on precision and less than half on the three other tests, a contradiction (margins absorb integer conventions). The ordinary section/Koszul and transfer requirements are those of the direct certificate, because only the bracket, alignment and reduction thresholds appear.

For fixed finite good prime set first let h grow, then use sufficiently large ordinary widths in the manuscript and the cofinal internal scale. The exact weighted Smith index has leading area U_qV_q/2; CRT and coefficient pigeonholing give eventual archimedean charge per step (4 rho y/c²)Σ log(q)/q, up to the convergent Σ log(q)/q² effect from replacing q+1 and the block ceiling. Reapplication of the same ≥a kernel bound on blocks, a=49/50, gives the local credit (a rho/c)Σ log(q)/q. The residual coefficient is largest at c=8y/a=(1501/6125)n. At that point 4y/c=a/2=49/100 of the available form degree, so the local division degree cap is inactive after discarding finitely many primes. The net coefficient is a² rho/(16y), giving the announced fraction; the gain over the earlier optimum is exactly 2500/1501. The fixed pencil cost and its order of limits do not change.

## What would be a second, distinct change?

[The Chapter 14 bracket elimination](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L60935-L60960) writes G_j[U,H^q] as a sum of two summands whose bracket powers of depth 0.005n already kill the grid intersection. The literal binomial expansion has the ordinary algebraic threshold 0.01n (each term reaches one of the two depths), rather than 0.03n. Making that substitution throughout the **transferred Chapter 14 comparison** is a separate audit, not assumed above. If its uniform 98% bound holds with the smaller exponent, the same calculation would use y=0.01002n and coefficient (12005/2004)rho/n. Reporting this third number without the extra comparison would conflate two different improvements.

The unconditional pieces here are the exponent envelope and the local integral lattice/degree calculation; the optimized slope credit uses the manuscript's conditional reapplication of the global machinery to the fused block.

**Companion citation audit.** The rank chapter prints I.9.14 for this transfer. [Weil's pinned audit](https://github.com/eliottcassidy2000/math/blob/66a5cbcb20ba6d5f0e3809bc0b192c6b72561b5f/research/weil-bsd-fused-weighted-chapter15-and-transfer-reference-audit.md) shows that this number in the companion is about Frobenius phase transport. The apparent intended rule is [I.9.7 and construction (9.19)](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L44588-L44622), which compares lengths of the ordinary intersection and of the original kernel. This updates the citation, not the status of the transfer: the whole-block comparison and saturated endpoint identifications remain premises.
