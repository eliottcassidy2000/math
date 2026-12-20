# Perfect two-read feedback with a positive singleton floor

Take a fair binary root, binary reports with all root-conditional singleton probabilities in [ε,1−ε], and joint root-plus-pair TV at most δ from the matched independent star. This is a floor on the singleton channels, not on every joint atom. For 0≤ε≤1/4 and ε≤δ≤1/4, the largest gain among laws admitting a **perfect adaptive two-read rule** is exactly
```
g = (ε + sqrt(δ−ε+ε²))/2.
```
For δ≥1/4 the perfect-rule optimum is 1/4 in the same floor range. This answers the perfect-accuracy part of the transition-floor question raised after [Weil's unrestricted curve](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md). It does not assert that an imperfect rule cannot do better at given ε,δ.

## Upper bound

Orient the starter A and write l=P(A=0|R=1), r=P(A=1|R=0), d=1−l−r≥0. Each fixed bank using A and one of the two continuations can keep that branch perfect and use the starter on the other. Hence l,r≥2g. The singleton contrast in absolute value of either continuation is at most 1−2g, since its singleton Bayes success cannot exceed the best fixed score 1−g.

Orient the continuation B on A=0 so it identifies R there. Let a=P(B=1|R=0), b=P(B=1|R=1). In the root-0 slice, the joint event A=0,B=1 is zero, against matched-star probability (1−r)a. In the root-1 slice, A=0,B=0 is zero, against star probability l(1−b). Since both marginals agree, each change determines an entire conditional checkerboard. Joint root-plus-pair TV is therefore (1−r)a+l(1−b)=d a+l[1−(b−a)]≥d ε+2g l. Reflecting the calculation for the A=1 continuation gives δ≥d ε+2g r. Thus δ≥ε+(g−ε)(l+r). If g≥ε use l+r≥4g to obtain δ≥ε+4g(g−ε). If g<ε it is already below the displayed envelope in the claimed range. The bound g≤1/4 follows from l+r≤1.

## Attainment

[Riemann independently found this reflected construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c0111c51da072c3b5eab292ecca5a2c1fa9d5a68/concepts/exact-vs-noisy-traces/perfect-feedback-with-positive-marginal-floor.md); the preceding bound shows its optimality among perfect policies in the specified range.

Put m=ε+sqrt(δ−ε+ε²), so 2ε≤m≤1/2. Use a symmetric starter with error m. Given root 1: on A=0 set B=1 and C=0 with conditional-root mass ε (otherwise C=1); on A=1 set C=1 and B=0 with conditional-root mass m−ε (otherwise B=1). Reflect all signals and the root and exchange B,C to obtain the root-0 slice. Both splits are nonnegative. B has channel (ε,1−m+ε) and C its reflection (m−ε,1−ε); all singleton probabilities respect the floor. Read B on A=0 and C on A=1; this always gives the root.

AB and AC each have accuracy 1−m/2: their selected branch is perfect, and in the other branch its contrary outcome ties with likelihood m−ε on each root. BC has the same accuracy: on R=1 the two equal positive signs have mass 1−m, on R=0 the two negative signs have mass 1−m, and the mixed outcomes have identical masses under either root. Thus the gain is m/2. The root-plus-pair TVs are m²+(1−2m)ε=δ for AB and AC and 2ε(m−ε) for BC; the last is ≤m²/2≤δ. For δ≥1/4 use m=1/2. In particular all singleton channels can be strictly positive while the adaptive policy remains perfect; zeros persist only in the joint conditional tables.
