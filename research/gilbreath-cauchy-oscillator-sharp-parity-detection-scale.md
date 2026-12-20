# The growing Cauchy staircase has a sharp one-register detection scale

[Euler's diagonal test](https://github.com/eliottcassidy2000/math/blob/687e964ae028bb17998acf3ce8c11030e2911945/research/euler-staircase-parity-uniform-detection-diagonal-test.md) reduces detection on either length parity to B=sum (Pr(X_i=1)−1/2)^2. Its growing-size threshold is
```
|t| ≍ 1/sqrt(m log m)
```
for **both** registers, despite their different fixed-size orders. More exactly, at fixed nonzero τ and t=τ/sqrt(m log m), the limit of B on **each** register is τ²/(16π²). Consequently TV to fair (and TV between opposite signs of t) tends to zero below this scale, is bounded away from zero at fixed τ≠0, and tends to one above it. This does not assert an exact critical TV profile.

## One scalar oscillator per named length

Take the [rank-one derivative](https://github.com/eliottcassidy2000/math/blob/57ad422506a234892484a2cf23167f0ce879a85c/research/gilbreath-opposite-star-cauchy-rank-one-clock.md) K'=wwᵀ/2 and the [vector update](https://github.com/eliottcassidy2000/math/blob/119858fdb43e333e8f62c83a8bf66d9407671c7e/research/euler-opposite-star-inactive-cubic-clock.md) w'=−M A w/2, M=2K−I, A=diag(1,…,m). The Cauchy displacement AL+LA=vvᵀ yields, after multiplication by (I+L)^(-1) on both sides, MAM=A−2wwᵀ. Also M'=wwᵀ. Differentiate the vector update and substitute:
```
w'' = A²w/4 − (wᵀAw)w,
w_i'' + Ω_i(t)² w_i=0,
Ω_i(t)²=[m(m+1) sech²(t/2)−i²]/4.
```
Here wᵀAw=2Np(1−p) by the exact binomial clock, with N=m(m+1)/2. This removes the moving matrix from the differential equation without throwing away the index i.

## Actual marginal shifts, without a joint Taylor expansion

By reflection it suffices to use t>0. Let ω_i=Ω_i(0), and define a_i²=w_i(0)²+w_i'(0)²/ω_i². Exactly one initial term is nonzero, according to parity, by the [fair](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) and [cubic](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) profiles. At t=τ/sqrt(m log m), uniformly in i and 0≤v≤t, Ω_i(v)²≥ω_i²/2 for large m: its change is at most O(m² t²)=O(m/log m), whereas ω_i²≥m/4. The oscillator energy `w_i'^2+Ω_i² w_i²` decreases for v≥0, since its derivative is `(Ω_i²)' w_i²≤0`. Thus `|w_i(v)|≤sqrt(2)a_i`.

Solve the forced constant-frequency oscillator by Duhamel, with forcing `(ω_i²−Ω_i(v)²) w_i(v)`. Uniformly over the same interval, the difference from the initial cosine or sine of amplitude a_i is at most
`C a_i m²t³/ω_i = O_τ(a_i (log m)^(−3/2))`,
because ω_i≥√m/2. Now ignore the O(log² m) lengths nearest m, one endpoint range in each parity. For all others ω_i t→∞ uniformly. Averaging each squared sine or cosine through [0,t] gives 1/2+o(1) uniformly; the Duhamel error is negligible by the energy bound. Therefore the actual marginal displacement is
```
Pr_t(X_i=1)−1/2 = (1/2)∫_0^t w_i(v)² dv = (1+o(1)) t a_i²/4
```
outside the ignored range. On that range the energy bound gives O(t a_i²) instead.

## Harmonic sum and threshold

For active i=m−2s one has `a_i²=i c_(m−s)c_s`. For inactive i=m−1−2s one has `a_i²=i c_(m−1−s)c_s (m²−i²)/(m(m+1)−i²)`. In either case, by the central-binomial estimate `c_s²=(πs)^(-1)+O(s^(-2))` for s≥1, the sum of a_i⁴ is `(m/π²)log m+O(m)`. To see that the inactive factor causes only O(m) change, its ratio differs from one by O(1/(s+1)), and the remaining summands are O(m/(s+1)). The first O(log² m) terms sum to O(m log log m), hence are negligible after multiplying by t². Squaring the actual displacements proves B→τ²/(16π²) on both sheets.

Finally each actual displacement is nonnegative and increasing for t≥0 by K'=wwᵀ/2, so B is also monotone. Comparing with arbitrarily small, or arbitrarily large, fixed τ proves the vanishing and diverging B regimes, even for t outside the oscillator range used above. Euler's diagonal test transfers those statements to TV. The marked time distinction parallels the [atlas's clock comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the fixed-size cubic coefficient alone would predict the wrong growing-size scale. This is a uniform-geodesic result at independent binomial time, not a prime-run result.
