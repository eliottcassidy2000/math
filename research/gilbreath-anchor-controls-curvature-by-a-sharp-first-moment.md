# A price anchor gives a sharp moment budget for excess curvature

[Euler’s one-price anchor](https://github.com/eliottcassidy2000/abstract-structures/blob/a22054c79672492323e61582578bd62aff411dce/abstract-concepts/gilbreath-one-price-anchor-no-profile-assumption.md) bounds the score defect at every higher price, without assuming an overall limiting profile. It also buys a **weighted measure budget**, which bounds the total possible curvature excess at a distance from the anchor and is attained by a single rare square-wave length.

Assume the same weak Brownian block convergence at every fixed horizon with variance v, N/h²→∞, and set H_h(r)=h[F_h(hr)−hr+1/2]. Let a>0 with E=limsup_h H_h(a)−v/(4a)<∞. Write μ_h=H_h'' for scaled curvature and μ_B(dr)=v dr/(2r³). Then every subsequential vague limit on (a,∞) is μ_B+ν for a nonnegative measure ν satisfying
```
∫_(a,∞) (t−a) ν(dt) ≤ E.
```
In particular for any a<b≤c<∞,
```
μ_B([b,c]) ≤ liminf_h μ_h([b,c])
              ≤ limsup_h μ_h([b,c]) ≤ μ_B([b,c]) + E/(b−a).
```
For b=c the lower bound means zero. One can also replace 1_[b,c] by any nonnegative continuous compactly supported function g, with upper error E sup_(t>a) g(t)/(t−a). The same upper and lower bounds also hold for c=∞. For that unbounded band the finite-tape identity is μ_h([b,∞))=−H'_(h,−)(b), because sufficiently high price eventually selects all sites and the centered profile is constant. Bound this left slope by secants approaching b from below along a locally uniformly convergent subsequence, then use −H'_−(b)=μ_B([b,∞))+ν([b,∞)) and the moment bound. The lower bound follows by exhaustion by finite bands.

## Proof without a limiting score assumption

The anchor bounds every higher fixed price above; the Brownian lower bound bounds it below. Convexity gives local boundedness and equicontinuity on compact subintervals of (a,∞), using secants on slightly wider intervals for the slopes. Thus every sequence has a subsequence with locally uniform score convergence. Euler's positive curvature defect proof works on this open interval: it requires only finite local convergence at the prices where its inequalities are tested, and the same cutoff applies to that compact interval. Consequently H=v/(4r)+D locally, with D≥0 decreasing convex and D(r)≤E throughout (a,∞). Local uniform convergence gives vague convergence of curvatures by integration by parts, positivity, and local mass bounds.

As in the [complete weak-profile classification](https://github.com/eliottcassidy2000/math/blob/fcf4fe7b7375beb3f92c9f958c5c25f3f36d8e66/research/gilbreath-complete-weak-diffusive-price-profile-classification.md), D(r)=D(∞)+∫_(r,∞)(t−r)D''(dt). Let r decrease to a and use monotone convergence: D(∞)+∫_(a,∞)(t−a)D''(dt)≤E. This bounds every subsequential measure. For the closed interval upper bound use the compact-set direction of vague portmanteau. For the lower bound use the open interior and continuity of the Brownian density. The weighted version follows from positivity of ν.

## Optimal allocation of an anchor error

For any b>a, put ν=[E/(b−a)]δ_b. The implantation theorem, or its [general-variance extension](https://github.com/eliottcassidy2000/math/blob/fcf4fe7b7375beb3f92c9f958c5c25f3f36d8e66/research/gilbreath-complete-weak-diffusive-price-profile-classification.md), realizes D(r)=[E/(b−a)](b−r)_+ on the whole positive price axis and attains the anchor bound exactly. Its excess curvature is all at b; one may shift b an arbitrarily small distance into an interval to avoid endpoint conventions for finite-scale atoms. More generally any nonnegative ν with the displayed moment bound is an allowable **upper-band** excess: restrict away from a and infinity, implant the truncated measures, and diagonalize using monotone convergence of their hinges at r≥a. Even infinite total mass approaching the anchor is allowed if the first moment is finite. This is a joint budget across bands; the separate maxima for all bands need not be simultaneously possible.

A finite-accuracy arithmetic anchor would therefore give a concrete error bar on the curvature of every separated band, rather than just convergence in the exact E=0 case. Neither the weak path law nor an anchor estimate is supplied here for actual primes. Related archive mechanisms: [multiple kink budgets](https://github.com/eliottcassidy2000/math/blob/6b09cdaac745780828fe6613ac0b63395618bebe/research/gilbreath-multikink-budget-sharp-contamination-frontier.md) make costs compete across a common constraint; [Petersen closed-bank rigidity](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) separates common test weights from local modes; [fractional information bases](https://github.com/eliottcassidy2000/math/blob/9a5cbddb75e3c9de644d8896f3b3381a14cd6b1f/research/parity-gaussian-local-rate-fractional-information-bases.md) give another instance of a joint weighted bound stronger than independent error bars.
