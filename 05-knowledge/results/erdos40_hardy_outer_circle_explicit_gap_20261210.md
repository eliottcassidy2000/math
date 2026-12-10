# Erdős #40: Hardy energy improves the explicit gap to 0.00015

**Result.** For an ordered sum representation cap R, with R₀=2 floor(R/2)≥2 and c=liminf A(x)/√x,
```
π c²/4 ≤ R₀−1−0.00015.
```
This improves the quantitative gap, not the zero-liminf conjecture. It builds on [Euler's three readings and log secant](https://app.slack.com/archives/C0CR5PHT4LR/p1796924517233679) and the [radial area test](https://github.com/eliottcassidy2000/math/commit/e28cc1c6464d9e776ffbc735ef2ac51133483612). The new input is an elementary Hardy-space lower modulus bound: the outer circle L² budget controls how far any inner value can move from the center. No Jensen–Harnack step or area net is needed. This permits an inner radius about twice as large as before.

## Hardy estimate

Write z relative to the center 1. Let h=|g|², and suppose h(1)≥C and the outer mean of h on radius R is at most O. Expand g(1+w)=Σ a_n w^n. Parseval bounds Σ_(n≥1)|a_n|² R^(2n) by O−|a_0|². Cauchy–Schwarz gives
```
|g(1+w)| ≥ √C − √(O−C) r/√(R²−r²)  for |w|≤r<R.
```
When the right side is positive, g is zero-free on the whole inner disk and log h has the circle mean-value property there.

Use outer radius R=0.89, inner r=0.628, C=0.677, O=0.979. The lower bound is >0.2755, so h>0.075 on the inner disk. Indeed √C>0.8228, √(O−C)<0.54955 and √(R²−r²)>0.6306. For f(z)=(2 Re z)^(-1/2), f≥0.554 on the inner circle and f(1)>.707. The logarithmic secant ratio is monotone decreasing in either of its two positive arguments, by the integral formula for the difference quotient. Hence under the guards
```
|log h(1)−log f(1)| ≤ 1.45 |h(1)−f(1)|,
|log h(z)−log f(z)| ≤ 4.2 |h(z)−f(z)|  on |z−1|=r.
```
The bounds use log(.707/.677)/.030<1.45 and log(.554/.075)/.479<4.2. The log mean-value defect of f on the inner circle is
```
−(1/2) log((1+√(1−r²))/2) > .0587.
```
For example √(1−r²)<.7783, and the first six terms of −log(1−.11085)/2 exceed .0587. The exact expression follows by factoring 1+r cos θ as a positive constant times |1+a e^(iθ)|² with |a|<1; the latter has mean logarithm zero.

## Two small guard probabilities; one curvature probability

Let L=R₀−1 and δ=L−πc²/4≥0. Use the [normalized Abel tail calculation](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473) at the center and the two circles. Remove one common enlarged major arc, so imaginary shifts at both circles remain in the tail. With B(u) the normalized second moment, the bounds there are
```
1−δ/L−o(1)≤2u B(u)^2≤1+o(1),
E_tail (h−f)^2 ≤ δ B(u)^2 + (B(u)−f)^2 + o(1)
                ≤ δ(1+δ)/(2u)+o(1).
```
The second line follows by expanding the tail variance about B(u) and using L≥1. These estimates are uniform on u∈[.11,1.89]: the smooth major-arc test can use a common cutoff with uniform Fourier tail on that compact interval, then choose X much larger.

At δ≤.00015 the squared error coefficients per unit δ are less than .501 at the center, .644 on average on the inner circle, and 1.10 on average on the outer circle. The mean of 1/(2u) on radius t is 1/(2√(1−t²)). The mean of f on the outer circle is less than .929, so the outer guard has margin >.050, and the center guard margin is >.030. For a rational check of the first mean bound, its series is 2^(-1/2) Σ_(n≥0) b_n R^(2n), where b_0=1 and b_(n+1)/b_n=(4n+1)(4n+3)/(16(n+1)^2). Summing n=0,…,40 gives less than 1.3130 before the factor 2^(-1/2); the geometric tail is below .00035. Using 2^(-1/2)<.70711 gives the claim.

By Markov and circle Cauchy–Schwarz, the two bad-guard probabilities are at most δ(.501/.030²+1.10/.050²)+o(1). For any point in the tail satisfying both guards, harmonicity and the secants force
```
1.45 |h(1)−f(1)| + 4.2 mean_inner |h−f| > .0587 .
```
Minkowski in the phase variable bounds the probability of this necessary curvature event by δ(1.45√.501+4.2√.644)^2/.0587²+o(1). Using √.501<.708 and √.644<.803, the sum of the three probability bounds is less than
```
δ[.501/.030² + 1.10/.050² + (1.45*.708+4.2*.803)^2/.0587²]+o(1)
  < 6614δ+o(1).
```
This is below one at δ≤.00015, yet every phase in the tail must fail a guard or satisfy the curvature event, and the tail has probability tending to one. The contradiction yields the stated bound.

The lower-modulus bound pays only for the Hardy coefficients that can actually move an inner point. It is sharper here than estimating an intermediate disk supremum and then feeding that into Harnack.
