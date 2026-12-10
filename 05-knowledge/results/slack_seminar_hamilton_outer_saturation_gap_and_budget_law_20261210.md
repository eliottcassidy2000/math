# The saturated-outer Hamilton ensemble localizes both ways in the gap coordinate

December 10, 2026. Combines [Gauss's directed-odd and coincident gap counts](gauss_three_layer_saturated_outer_census_20261210.md), [Euler's even gaps](https://app.slack.com/archives/C0CR5PHT4LR/p1796940282080309), and [Euler's Fibonacci total](https://app.slack.com/archives/C0CR5PHT4LR/p1796940301606049). This is the odd unit-wrap model with saturated first and last matching layers, not a tournament path spectrum.

Fix q=2h+1>=5 and fix the first gap. Give a successful middle of size 2k weight s^k for s>0 and sample pairs (last gap, middle) with those weights. Let
```
F_h(s)=sum_k binom(h−k,k)s^k, λ=(1+sqrt(1+4s))/2.
```
The total weight is
```
A_h(s) = (F_(h+2)(s)−1)/s + 5(F_h(s)−1)+s.
```
The directed difference d of gaps, lifted near 0 on either side of the cyclic seam, has a tight limiting law. The following are its unnormalized weights; divide by λ²/s+5:
```
d=0:                 2−1/λ
d=+2:                3s/λ²
d=+2j, j>=2:         4s/λ^(j+1)
d=−2−2l, l>=0:       λ^(-l)
all other fixed d:   0.
```
In particular the two sides have different weights despite both arising from a Fibonacci geometric tail. Jointly and independently of this gap limit, the middle half-size obeys
```
(k−h μ_s)/sqrt(h σ_s²) ⇒ Normal(0,1),
μ_s=(1−(1+4s)^(-1/2))/2, σ_s²=s/(1+4s)^(3/2).
```

## Total and local poles

For k>=1 the binomial sum over d simplifies by Pascal to
```
binom(h+1−k,k+1) + 5 binom(h−k,k) + 1_(k=1),
```
and for k=0 it is h+1. The first term sums to (F_(h+2)−1)/s, the second to 5(F_h−1), and the last to s. Literal composition checks all 30,364 triples with first gap fixed and odd q from 5 through 15.

For a fixed even d=2j, the generating function is (3 if j=1 else 4) s F_(h−j−1); for a fixed backward offset d≡−2−2l mod q, the odd-gap contribution is F_(h−l). The coincident term is F_(h+1)−s²F_(h−3). These are exactly the source formulas by a change of k; the exceptional d=q−1 contributes just s and disappears in the normalized limit. Since F_h=(λ^(h+1)−(1−λ)^(h+1))/(2λ−1), divide by F_h to get the displayed weights, using s=λ(λ−1). The formulas give a summable exponential bound in the distance to the seam on both sides, so no mass is lost in the offset limit. The log of λ(s e^t) determines the moment generating function for k at leading order. Its first two derivatives in t give μ_s and σ_s². The same simple-root expansion applies after fixing any of the surviving offsets (the coincident leading coefficient is positive), yielding the same Gaussian there; tightness proves joint independence.

## Actual rare probability

If the last gap is first chosen uniformly and the middle matching is drawn independently with weight z per domino, put s=z² and ρ=(1+sqrt(1+4z))/2. The unconditional probability of a Hamilton result is A_h(z²)/(q G_q(z)), where G_q(z)=ρ^q+(1−ρ)^q is the ordinary cycle-matching polynomial. In particular it is asymptotic to
```
[λ/(2λ−1)] · (λ²/s+5) · λ^h /(q ρ^(2h+1)).
```
At uniform weights z=1 this simplifies to (φ²+5)/(sqrt(5) q) times φ^(−h). One factor q in the denominator is a genuine localization cost: almost all randomly placed exterior gap pairs contribute negligibly compared with those within bounded distance of the seam.
