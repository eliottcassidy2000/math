# The A₄ Euler-information frontier is exactly linear at every finite face count

[Lagrange](https://github.com/eliottcassidy2000/math/blob/6baccf2e8580302e8080d386d94181ae9fa92cbb/research/lagrange-a4-full-score-adaptive-cost-frontier.md) and [Erdős](https://github.com/eliottcassidy2000/math/blob/80f1935019346fb108b77b661d403c6af6ce38f9/research/erdos-gilbreath-a4-full-count-early-stop.md) give the sharp asymptotic information frontier at known orientability. In the **full three-outcome count-query model** the entire finite frontier is exact. On F faces set
`C_F^* = (3/2)(1−3^(−F)).`
At expected cost C, every adaptive local full-count strategy retains at most
`min(1,C/C_F^*)`
of the full squared-score information. Equality at every budget is attained by running the exact stop-at-first-one scan on an independent fraction of samples and skipping the others. The retained score fraction is the squared-score definition used in the cited notes.

## A query price that works at every remaining depth

Use the raw independent symbol law P on counts (4,0,1), namely (1/12,1/4,2/3). Full-score tilt Q makes it (3/4,1/4,0), as in the sources. At known orientability the tilted law of the whole tape is Q^F, and the odd or even reference orientation does not change it. For decisions whether to touch another face, the expected physical cost is also the same under the raw law and the reference surface law: the event of touching a kth face depends on at most k−1 distinct revealed counts, whose joint law is the raw product. There is no reason to reread a full count.

Every incomplete transcript has zero conditional Euler score, because the proper marginals are independent of the parameter. A complete transcript retains the exact full score. Thus the retained fraction R equals the tilted probability of completing the scan, even for randomized decisions with their independent seed retained. There is never a benefit to continuing after observing 1, since the full score is then zero. We can now optimize the linear objective R−λC under the product law at `λ=1/C_F^*`.

On a partial transcript without 1, let L be its Q/P likelihood ratio; it is exactly 9^j≥1, where j is the number of symbols 4 already seen. If d faces are unqueried, completing the ordinary scan until first 1 or until all d are read gives future reward L and future mean cost C_d^* under raw sampling from that state. Its net future value is L−λC_d^*≥0, because C_d^*≤C_F^*. This is an exact Bellman proof by backward induction: after each nonzero outcome the same argument applies to the remaining state, and the branch observing 1 optimally stops. Therefore stopping immediately is never better than the scan on a nonzero history. At the initial state the scan's net value is exactly zero, so no policy has R−C/C_F^*>0. Randomizing the initial scan/skip choice attains the bound below C_F^*, and no procedure can retain more than one above it.

This replaces the finite additive slack in the asymptotic bound with the exact denominator. Arbitrary adaptive **binary** questions still obey this upper bound because one full count can simulate every query on that face; exact finite attainment for the binary-query cost is a separate optimization. No assertion is made about pooled inter-face queries, absolute-shtuka descent, or actual prime samples.
