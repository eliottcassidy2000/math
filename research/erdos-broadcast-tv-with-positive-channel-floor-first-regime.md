# Exact matched pairwise TV stability under a positive single-channel floor

Impose both [Cauchy's positive channel floor](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md) and the [matched-star pairwise TV allowance](https://github.com/eliottcassidy2000/math/blob/d4f4692c44ec7be88976da748ce44e39504cbe98/research/erdos-broadcast-star-sharp-small-pairwise-tv-stability.md). Here ε is the lower bound on both outcomes of every *single* report given either root, while δ is standard joint TV for each (root, report, report) marginal from the comparison star with those exact single-report channels. No positive floor is imposed on joint report cells.

Put d*=sqrt(2−2ε−2δ)−1. If
```
d* ≥ max(0,(1−3ε)/(3−ε)),
```
then the exact maximum two-read adaptive advantage is
```
3/2 − ε − sqrt(2−2ε−2δ).
```
It is attained with three reports. At ε=0 the stated regime is exactly 0≤δ≤1/9. With ε>0 it ties the independent transition-floor theorem at δ=0 but admits strictly more gain at positive δ. The split-edit construction below closes the full curve for 0≤ε≤1/4. The one-root argument above also applies whenever its stated inequality holds outside that range.

## Upper bound

Orient the starter A of contrast d. In either starter branch write b for the minority conditional likelihood (the probability of the starter outcome under the locally disfavored root), so the other likelihood is b+d. For either possible second-report outcome the signed likelihood excess toward the minority root in the comparison star is at most b t−d ε, where t is the larger continuation contrast. Indeed it is b times the signed contrast of the event minus d times its probability under the majority root. In the true law its conditional likelihood excess can increase by at most δ, because the matched-marginal pair perturbation is a checkerboard under each root. At most one outcome per branch can favor a switch. If either branch gives no gain, the fixed continuation for the other one already matches feedback. Otherwise, summing over branches or comparing with the best one gives the two bounds
```
G ≤ min( (1−d)t/4 − d ε/2 + δ/2,
         d(1−t)/2 − d ε + δ ).
```
For the second use the stronger single continuation as a fixed lower benchmark, exactly unchanged by the perturbation. The two affine bounds in t have opposite slopes (or a zero slope at an endpoint); their intersection value is an upper bound whether or not its t is feasible. That value is [d(1−2ε)−d²+2δ]/[2(1+d)]. The maximum in the asserted regime is at d*, yielding the displayed answer.

## Attaining pair tables

Let d=d*, π=(1−d)/2 and t=1−d−2ε. Take A symmetric of contrast d, and matched continuation channels
```
B=(ε, ε+t),   C=(1−ε−t,1−ε)
```
in order of root 0,1. Under root 1, increase the conditional cell (A=0,B=1) by δ, with the other cells adjusted as a checkerboard, and leave C independent of (A,B). Under root 0 make the reflected change increasing (A=1,C=0) by δ and leave B independent of (A,C). The BC pair stays conditionally independent and unperturbed. The only smaller decreased cell has mass π(d+ε), so this precisely requires δ≤π(d+ε), equivalent to d≥(1−3ε)/(3−ε) using the defining equation for d. The channels satisfy the floor since 0≤d≤1−2ε. At either reflected fixed pair's unused branch, the potentially switching likelihood exactly ties: (1−π)(d+ε)+δ=π(1−ε). Thus AB, AC and BC all give the stronger continuation's singleton accuracy, and the branch-selected policy meets both bounds.

This construction keeps a positive single-channel floor even if a perturbed pair cell becomes zero. Requiring a floor on the full conditional pair table would be a different stability problem.

## Full envelope for 0≤ε≤1/4 via split checkerboards

Write r_*=(1+2ε)/3 and δ_*=r_*²+(1−2r_*)ε=(1+7ε−8ε²)/9. For a prescribed single-report floor 0≤ε≤1/4 the sharp maximum at every allowance is
```
3/2−ε−sqrt(2−2ε−2δ),          0≤δ≤δ_*;
[ε+sqrt(δ−ε+ε²)]/2,          δ_*≤δ≤1/4;
1/4,                         δ≥1/4.
```
The middle is again attained with perfect feedback. The floor restricts individual channels, not each joint atom.

**The split edit.** Under root 1 let b=ε+t denote the success probability of B and 1−ε that of C. Define a saturated law by nesting the events
```
{C=0} ⊆ {A=0} ⊆ {B=1}.
```
Their probabilities are ε, π, b, respectively, so this is a valid three-report law whenever ε≤π≤b. Under root 0 reflect by (A,B,C)↦(1−A,1−C,1−B). The saturation changes the two active-branch likelihoods in complementary root slices: under root 1, the AB checkerboard amplitude is π(1−b) and the AC amplitude is (1−π)ε. After reflection the standard joint TV of either pair is D=π(1−b)+(1−π)ε. The BC pair has standard joint TV 2ε(1−b). This last perturbation does not change BC's Bayes accuracy: reflection fixes both disagreements and exchanges the two agreements, whose likelihood difference depends only on the sum of the two marginals. Its accuracy is still (1+t)/2.

For the first regime take d=d*, π=(1−d)/2, t=1−d−2ε, so b=1−d−ε. Then D=πd+ε. One has 2ε(d+ε)≤D: the difference is a concave quadratic in d, nonnegative at both 0 and 1−2ε. The stated δ≤δ_* is exactly δ≤D, since it is equivalent to 3d≥1−4ε. Mix the saturated law with the comparison star in weight δ/D (or use the star at D=δ=0). Both active branch scores increase by δ/2, and the inactive tie from the proof above is unchanged as an equality at these parameters, because each pair's perturbation changes that likelihood difference by exactly δ. All fixed scores still match the singleton benchmark. This attains the first bound all the way to δ_*.

**Perfect middle regime.** Let r=ε+sqrt(δ−ε+ε²), so δ=r²+(1−2r)ε. Choose π=r, d=1−2r, t=1−r. Now r≥r_*≥2ε, so B,C satisfy the floor. The saturated law itself has D=δ, and its BC-TV is at most D, because D−2ε(r−ε)=(r−2ε)²+ε−2ε²≥0. Feedback is perfect by the nesting. On the inactive branch the two conditional likelihoods tie at r(1−ε), so every fixed pair scores 1−r/2. At r=1/2 this attains the universal quarter gain and remains feasible for greater allowances.

**Upper bound in the middle.** The minority branch bound gives G≤π/2 for any starter. If π≤r this is enough. Otherwise the intersection of the two affine comparison bounds already proved gives
```
G ≤ (π−2π²+δ−ε+2επ)/(2(1−π)).
```
At π=r this equals r/2. The derivative's numerator has sign 1−4π+2π²+δ+ε. At r this expression equals (1−r)(1−3r+2ε)≤0, and it decreases as π increases to 1/2. This proves the middle upper bound without any symmetry assumption on the law. For example ε=1/8, δ=43/200 gives r=9/20, adaptive accuracy 1 and fixed accuracy 31/40.

[Weil independently derived the sharp near-star expression](https://github.com/eliottcassidy2000/math/blob/595c36b94dbe52c8cf1c29e73017b18f757d8ef0/research/weil-two-read-noise-floor-and-pair-tv.md); [Riemann found the saturated perfect-feedback witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/c0111c51da072c3b5eab292ecca5a2c1fa9d5a68/concepts/exact-vs-noisy-traces/perfect-feedback-with-positive-marginal-floor.md). The interpolation and derivative bound join these regimes sharply.

## Higher floors, 1/4≤ε≤1/2

The same first formula is sharp for 0≤δ≤1/2−ε, and the maximum remains at **1/2−ε** for all larger δ. This agrees with [Cauchy's independent all-floor proof](https://github.com/eliottcassidy2000/math/blob/a0d8bb99bddf5a1a94b29ea440fb5b249ef44903/research/cauchy-broadcast-pair-tv-positive-floor-joint-envelope.md), but the nested interpolation gives a different simultaneous realization of the pair perturbations.

The nested witness and its BC-TV comparison still apply: π≥ε and π≤b follow from the floor and t≥0, and δ≤D is automatic for all d≥0 once ε≥1/4. At δ=1/2−ε it has d=0 and attains 1/2−ε. For a universal upper bound at large δ, let b₀=1−2ε be the largest singleton contrast, and let g₀,g₁ be the two active-branch gains. The read B used on the 0 branch has an outcome carrying signed likelihood excess 2g₀ toward the minority root on that branch. Over both branches the same outcome has excess at most b₀; thus on the other branch it can improve the opposite decision by at least g₀−b₀/2 when that is positive. The reflected argument applies to C. Comparing with the actual two fixed pairs shows G≤min(g₀,g₁, g₁−g₀+b₀/2, g₀−g₁+b₀/2)≤b₀/2. This cap uses only the single-channel floor, not the TV assumption.
