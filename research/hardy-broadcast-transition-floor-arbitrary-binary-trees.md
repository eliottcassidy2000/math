# A prescribed channel floor gives the same sharp two-read gain on trees as on stars

Combine [Gauss's binary-fork inequality](https://github.com/eliottcassidy2000/math/blob/43ea6d41f57d73a9f2f4d0b70de39fcc2f493b4a/research/gauss-broadcast-asymmetric-two-read-global-tree-optimum.md) with [Cauchy's star floor](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md). For a fair binary root, arbitrary finite rooted binary-state broadcast tree, and every transition probability at least e in [0,1/2], the two-read feedback gain is at most

    (sqrt(2−2e)−1)^2 / 2.

A three-leaf star attains it. For 0<e<1/2, an extremizing two-read policy must use two distinct continuations, both direct children of the root; the starter may be deeper. The model permits asymmetric channels and requires distinct observed leaves.

## Where the floor enters

Let the first read A have contrast d=P(A=1|R=1)−P(A=1|R=0)≥0 after relabeling. Set l=P(A=0|R=1), r=P(A=1|R=0). For one candidate continuation B of contrast t_B≥0, use the common ancestor U and the monotone conditional rates a_i=P(A=1|U=i), b_i=P(B=1|U=i) as in Gauss. Let Δ=P(U=1|R=1)−P(U=1|R=0)≥0. Then d=Δ(a_1−a_0) and t_B=Δ(b_1−b_0). The two observations are independent given U. The only possible Bayes switch on branch A=0 is the outcome B=1. Twice the raw gain on that outcome is

    Δ[(1−a_1)b_1−(1−a_0)b_0] = (1−a_1)t_B−d b_0 ≤ l t_B−d e.

Indeed l≥1−a_1, and b_0≥e because a positive-length path composes binary channels whose entries lie in [e,1−e]. The opposite branch by reflection has raw gain at most r t_B−d e in the same units. Writing t=max(t_B,t_C) for the two chosen continuations, the original fixed-pair and best-single comparisons apply. If either branch gain vanishes there is no feedback advantage; otherwise the advantage is bounded by

    min((1−d)t/4−d e/2, d(1−t)/2−d e).

The two lines cross at t=2d(1−e)/(1+d). At fixed d their minimum is bounded by the crossing value; optimizing over d gives d*=sqrt(2−2e)−1 and the stated maximum. Cauchy's explicit star has that d*, symmetric starter, and continuation channels (e,e+t) and (1−e−t,1−e), with equality in both comparisons.

## Equality cannot hide a noisy shared fork

For 0<e<1/2 the maximum is positive, d*>0, and both branch and both envelope comparisons must be tight: at the intersection, equality in the bound derived from the sum of the branch gains forces equality in each branch upper bound. If U is not the root, l−(1−a_1)=(1−P(U=1|R=1))(a_1−a_0)>0 on A=0; the corresponding difference on A=1 is P(U=1|R=0)(a_1−a_0)>0. Thus neither chosen continuation shares a non-root fork with A. Moreover the A=0 continuation must attain b_0=e at its endpoint, and the A=1 continuation must attain b_1=1−e. With two or more edges and positive floor, the penultimate state has full support under either root. An endpoint probability e or 1−e then forces the final edge's two rates equal, yielding zero contrast, impossible at this positive optimum. So each continuation is a direct child of the root. The first read does not have to attain a floor value.

As a separate specialization without a floor, equal stand-alone strengths force t=d in Gauss's envelope, so every such tree also obeys the sharp star bound d(1−d)/4, maximized at 1/16. This does not classify all extremizers in that separate case.
