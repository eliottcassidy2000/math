# Testing overlap with unequal flip weights: a tilted entropy and a local balance factor

[Euler's unequal-weight moment calculation](https://github.com/eliottcassidy2000/math/blob/e30eb44848f0c302c5d565eb1d13871d7ea4ad5a/research/euler-gilbreath-asymmetric-gaussian-fold-crossover.md) gives the local fractional defect. In the testing crossover it combines with a global tilt determined by the *separated mixture's tilted log weights*. The formula works even for nonidentical lane weights bounded away from zero and one.

For Q lanes let the two orientation probabilities at lane i be w_i and 1−w_i, with w_i in [ε,1−ε], fixed ε>0. Retain the common paired Gaussian shift. Write a²=2λ/Q=8x, τ_Q=Qe^(−x)/a, and define
```
s_i = (1/2) log(w_i/(1−w_i)),
m_i = −log(2 cosh(s_i)) + s_i tanh(s_i/2),
b_i = sech(s_i/2).
```
Use bars for lane averages. Let S be the sum of the testing overlaps of the individually weighted Gaussian components. As in [the equal-weight testing window](https://github.com/eliottcassidy2000/math/blob/61ea2ea41616904eb2487434a62b2e62d9b771c9/research/gilbreath-full-cube-testing-overlap-crossover.md), if Q,x→∞ and τ_Q stays bounded, then
```
log[(1−T)/S] = −K_H τ_Q exp(m̄/3) b̄ + o(1).
```
For identical weights the coefficient is a closed function of w. It is strictly maximized at the unbiased weight w=1/2, where it equals 2^(−1/3)K_H. This conclusion about maximality is for identical weights; the displayed averages give the general heterogeneous comparison.

## Centering the separated-component tilt

Define
```
m_i(p)=[w_i^p log w_i+(1−w_i)^p log(1−w_i)]/[w_i^p+(1−w_i)^p].
```
Under the normalized sum of component p-tilts, orientation labels are independent with plus probabilities w_i^p/(w_i^p+(1−w_i)^p), and the lane normal conditional on sign has mean ±pa. The log of the individually weighted component is Gaussian of variance 3λ conditional on the labels; its center is 3λ(p−1/2) plus the sum of the selected log weights. Choose p so the unconditional center vanishes, i.e.
```
3λ(p−1/2)+Σ m_i(p)=0.
```
The left side is strictly increasing; bounded weights and a Taylor expansion give p=1/2−m̄/(12x)+O_ε(x^(−2)), with m_i=m_i(1/2). The residual random center has variance O_ε(Q), hence is o_P(sqrt(λ)). By Gaussian integration the separate tilt's threshold-kernel expectation is asymptotic to [1/p+1/(1−p)]/sqrt(6πλ).

At each lane Euler's normalized defect is
```
κ_i = [K_H b_i + o(1)] exp(−p²a²/2)/a
```
with uniform errors by compactness of the weights. Since p²a²/2=x−m̄/3+O_ε(1/x), multiplying these exact tilt-mass ratios gives the formula for log tilt-mass ratio.

## From tilted mass back to testing

For a lane draw first the component sign and its shifted normal from the comparison tilt. If the chosen sign is h and its weight u, its log lane contribution differs from the folded log contribution by log(1+((1−u)/u)exp(−2haZ)). Its expected absolute value is O_ε(exp(−p²a²/2)/a): substitute y=haZ and then v=ay in the tilted integral; the integrand is bounded by a constant times e^(pv)log(1+Cexp(−2v)), integrable uniformly near p=1/2. On the normal coordinate the true tilt is exactly the comparison tilt accepted with probability
```
[(w_i e^(aZ)+(1−w_i)e^(−aZ))^p] / [w_i^p e^(paZ)+(1−w_i)^p e^(−paZ)].
```
By Euler's localized concavity-gap integral the rejected mass and its first absolute aZ-moment are both O_ε(exp(−p²a²/2)/a); the latter follows by inserting |v| under the same exponential envelope. An accepted replacement normal contributes expected absolute folded log weight O_ε(1+a²). Thus the coupled total log displacement is O_ε((1+a²)τ_Q) in expected absolute value. The common paired Gaussian noise of variance λ gives the same threshold-smoothing argument as in the equal-weight model. The displacement is o(sqrt(λ)) at the critical window; for bounded τ_Q including τ_Q→0 one can split x≤sqrt(Q) and x>sqrt(Q) as in that proof. Hence the testing threshold expectations have ratio 1+o(1); there is no further constant.

For identical weights, write s≥0 by reflection and y=s/2. Differentiating log of the coefficient exp(m(s)/3)sech(s/2) with respect to y gives
```
[−2 tanh(2y)−tanh(y)+2y sech²(y)]/3 <0       (y>0),
```
using y sech²(y)≤tanh(y). At zero the coefficient is 2^(−1/3).

The [calibrated pool sign](https://github.com/eliottcassidy2000/math/blob/12a0c591614867a0658937a2d06364d30ee0969a/research/gilbreath-calibrated-endpoint-critical-window.md) supplies a separate instance where unequal orientation weights alter a testing law. The [marked beta derivative](https://github.com/eliottcassidy2000/math/blob/300475037de282dfc5ef1119961019c1c2795a73/research/gilbreath-full-cube-testing-second-order-offset.md) separates the local defect from motion of its saddle. The [common-channel calibration](https://github.com/eliottcassidy2000/math/blob/88e2d3eb817e58f5625008d57e9d0bb436254c51/research/euler-broadcast-two-read-star-tv-stability.md) likewise preserves the comparison frame while measuring the residual decision cost. This is a Gaussian model comparison, not a prime statistic.
