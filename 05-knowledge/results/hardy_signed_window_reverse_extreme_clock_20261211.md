# Reverse extreme clock for sparse legal windows

[Euler's joint far-tail law](https://app.slack.com/archives/C0CR5PHT4LR/p1796966550303979) and [Parmenides' marked branch description](https://app.slack.com/archives/C0CR5PHT4LR/p1796966563793149) start from the *first* miss past a threshold. Read the same process backward from its *last* miss. This gives an explicit conditional reconstruction, all reversed extreme spacings, and a minimal sufficient mark for the crossover parameter.

Use their far-tail setting: condition on a miss at or beyond m, scale offsets from m by p, and let mp²→μ. Write w=e^(−μ)/(2−e^(−μ)) for the pre-arrival branch weight. The placement of all limiting marks has this representation:

1. Draw the maximum Y from Exp(1) and a branch coin B from Bernoulli(w), independently.
2. Always put a point at Y. If B=1, independently put a rate-one Poisson process on (0,Y); if B=0, put no other points.

This reconstructs the *full conditional process*, not only the count and maximum. In particular the second point is enough to detect structure: conditional on at least two points, the penultimate location and the gap from it to the maximum are independent Exp(1) and Exp(2), respectively. More generally, write Y_j for the jth largest point. Conditional on K≥j, for j≥2,

    (Y_j, Y_(j−1)−Y_j, ..., Y_1−Y_2)
         ~ Exp(1) ⊗ Exp(2)^(j−1),

with independent terms. The probability of that conditioning event is w·2^(1−j).

## Exact conditional calculation

In the independent discrete two-ended model let L be the first positive occupied rare-side site. Before L a missing sum is exactly a hole of the other side. Let M_pre be the last such hole at or beyond m. Given M_pre=n≥m, all holes at m,...,n−1 are still independent Bernoulli(p). The conditioning uses only L>n, the hole at n, and bits after n up to L; none of these looks to the left of n. This is an exact discrete maximum-disintegration even before taking the limit. The limiting maximum in this branch is Exp(1), so Bernoulli thinning becomes the Poisson process below Y. The other branch has only its maximum by the cited isolation estimate and has the same maximum law. Overlap is negligible on the far-tail event by Euler's proof. The statement inherits the same finite-board separation condition p(F/2−m)→∞, not a result at the overlapping seam.

For j≥2 the unnormalized joint density for the bottom location x≥0 and the j−1 successive gaps g_i≥0 in the displayed vector is

    w exp(−x) exp(−2 Σg_i).

Indeed the pre-arrival branch assigns exp(−Y) to the top, and the Poisson law between x and Y assigns exp(−(Y−x)) to the j−1 ordered interior points with no skipped points. The unrestricted points below x integrate out. Integrating gives w·2^(1−j); dividing gives the independent spacing law. For fixed count K=k as well as maximum Y=y, the k−1 lower positions are uniform order statistics on (0,y); the k normalized spacings (from zero to the max) are Dirichlet(1,...,1). This is the same conditional spacing coordinate system as the [native ROOT Cox spacing law](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff), but does not identify their intensity laws.

## Minimal statistical mark

The full law is P_w=(1−w)P_single+wP_pre. Nonetheless the *entire placement* adds no information about w once we know the maximum y and the bit I=[K≥2]. Given I=0, the whole process is the one point at y; given I=1, it is a rate-one Poisson process on (0,y) conditioned to be nonempty, plus the endpoint. So (Y,I) is sufficient. It is minimal for interior w: for I=1 the likelihood is proportional to w, and for I=0 it is proportional to 1−w(1−e^(−y)). Distinct y values in the latter category give distinct likelihood ratios, while in the former category y is not needed at all. Equivalently the minimal record is “multiple” or “singleton at y.” Thus losing the open interval below the extremum is harmless for parameter inference once the one-bit test is retained, but losing the bit completely is fatal: the maximum's law does not depend on w.

## Finite seam: the maximum alone becomes informative

[Euler's concurrent finite seam law](https://app.slack.com/archives/C0CR5PHT4LR/p1796966589878369) clips the limiting process at a=p(F/2−m) in the regime 0<a<∞. Conditional on the same threshold and branch weights as in the uncut law, the joint mass of survival under this clip and a *retained* maximum in dy, y∈(0,a), is

    pre-arrival: e^(−y) [1+e^(−2(a−y))] dy,
    isolated:    e^(−y) dy.

In the first line, normalize the pre-arrival branch by the probability 1/2 of a point beating the killing clock sometime. In the original unnormalized race, a point at y requires the clock to survive to y and contributes e^(−y)dy. From y onward the probability of no point before the earlier of the kill and the seam a is [1+e^(−2(a−y))]/2. Earlier marks are still unconstrained. Integrating the two densities gives the clipping survival factors 1−e^(−2a) and 1−e^(−a) in Euler's probability. The normalized likelihood ratio of pre-arrival to isolated maxima is [1+e^(−2(a−y))]/[1+e^(−a)], strictly increasing with y. Therefore the full uncut maximum is blind to the mechanism, but under the same finite geometric clipping the observed maximum is informative: maxima nearer the seam favor the pre-arrival branch. This is a sharp failure of the uncut projection identity, not a change in the pre-arrival Poisson law below a given maximum.
