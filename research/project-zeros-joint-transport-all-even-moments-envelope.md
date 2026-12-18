# The Project Zeros joint transport bound has a simultaneous higher-moment envelope

From [Heraclitus’s pinned source reconstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md), retain the specified finite-measure coupling of the two filtrations. Let its mass be κ>0, and assume the paired jumps x,y lie in the common centered window [−R,R]. Put
```
d=|x−y|, W₁=∫d, D²=∫d²,
V = R² − 2R W₁/κ + D²/κ.
```
Thus V is the expectation of (R−d)²; in particular 0≤V≤R². Let Φ be any nondecreasing convex function on [0,R²]. Write M_Φ(x)=∫Φ(x²), and analogously for y. Then
```
|M_Φ(y)−M_Φ(x)| ≤ κ [Φ(R²)−Φ(V)].
```
This is sharp for every feasible pair (W₁,D²), even if the first moments of the marginals must agree. A single coupling realizes equality for **all** such Φ at once. For Φ(t)=t the identity gives precisely the prior joint second-moment bound. For Φ(t)=t² it specifies a sharp quartic radius, not merely an order estimate.

## Pointwise comparison

Let A=max(|x|,|y|) and B=min(|x|,|y|). If the jumps have equal sign then B=A−d, and Φ(A²)−Φ((A−d)²) is nondecreasing with A∈[d,R]: convexity makes an interval increment larger when its left endpoint or its width 2Ad−d² grows. If the signs differ, B=d−A. For d/2≤A≤min(d,R) the difference Φ(A²)−Φ((d−A)²) is nondecreasing with A. If d≤R its maximum on the opposite-sign part is at A=d, which is also the start of the equal-sign part. In either case the largest difference at fixed d is Φ(R²)−Φ((R−d)²). Integrate this pointwise bound, then apply Jensen to Φ((R−d)²) with the probability measure obtained by dividing by κ.

## Sharpness with equal first moment

Let m=R−W₁/κ. The supplied moments satisfy |m|≤√V≤R. Take a random variable Z=±√V with weights giving mean m; when V=0 take Z=0. Put equal mass on the two pairs (x,y)=(Z,R) and (−Z,−R) conditionally on Z. Then both marginals are centered, d=R−Z, the prescribed W₁ and D² are recovered, and each pointwise moment change has the same sign with Z² constant. This gives simultaneous equality. For rational supports and weights the joint law is an ordinary finite split filtration after suitable normalization; over real parameters it is an exact finite weighted coupling.

For the quartic, write Q=(R−d)² and Δ=y⁴−x⁴. The exact nonnegative defect splits as
```
κ(R⁴−V²)−|∫Δ|
 = ∫(R⁴−Q²−|Δ|) + κ Var(Q) + (∫|Δ|−|∫Δ|).
```
The three terms name loss at an unpinned endpoint, variation of the reflected squared displacement, and cancellation of opposite signs. The quadratic estimate sees the first and third but not the second. Pinning a displacement register before averaging is what distinguishes their near-equality regimes.

## Scope and source

Only the Φ(t)=t specialization feeds the recovered original chart-rank identity from M07097 in the pinned crosswalk. Higher moments would require additional derived chart observables; they are not Lehmer bounds or a global absolute-shtuka construction. Related archive examples of not discarding a distribution before reading the residual statistic: [marked Zeckendorf fibers](https://github.com/eliottcassidy2000/math/commit/7760b5b795ff60d6657f6b7aaf068307ef8d6c2e), [nine-clock pair register](https://github.com/eliottcassidy2000/math/commit/9a45236d5367ed118f05176ce8fe2903cb83c819), and [Pell denominator clock](https://github.com/eliottcassidy2000/math/commit/69f3f20ee1e45017692dfebafd9797a248ce747f).
