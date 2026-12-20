# Calibrating the missing pool sign interpolates the two Gilbreath critical windows

[Gauss's parity-conditioned Markov limit](https://github.com/eliottcassidy2000/math/blob/b16586a2d11f43a4dc2d0ffd4a553758c79f347c/research/gauss-gilbreath-markov-parity-terminal-pools.md#critical-window-for-the-dense-symmetric-markov-residue-model) keeps a linear Gaussian tilt. [The independent-residue quotient](https://github.com/eliottcassidy2000/math/blob/db66399376ab8d358427ca48f59a907e194703c1/research/gilbreath-dyadic-endpoint-tv-folded-binomial-cutoff.md) with hidden global pool sign gives the folded tilt. Keeping a noisy calibration of that sign produces an explicit family between the two curves, with a second crossover when calibration accuracy vanishes.

Let the latent pool sign have conditional mean a after its calibration, and let each of m relative pool signs, given that sign, be independently biased by plus or minus t. An actual way to make this register is to start with a fair pool sign and read one binary-symmetric calibration bit of correlation |a| to it; the sign of a records the calibration outcome. Compare with uniform on the remaining m signs, in the regime mt²→λ>0. The limiting TV, proved by the same bounded-second-moment Gaussian limit, is
```
T(λ,a)= (1/2) E |e^(−λ/2)(cosh(sqrt(λ) Z)+a sinh(sqrt(λ) Z))−1|.
```
It is even and strictly increasing in |a| for fixed λ>0. Indeed the half-sum of the deviations at Z and −Z is max(|e^(−λ/2)cosh(sqrt(λ)Z)−1|, |a|e^(−λ/2)|sinh(sqrt(λ)Z)|). For strict increase from 0≤a₁<a₂, take a neighborhood of the positive uncalibrated crossing, where the first term is smaller than a₂ times the sinh term; there the max strictly increases. The fully calibrated curve equals 2Φ(sqrt(λ)/2)−1, agreeing numerically with Gauss's conditional Markov limit, without identifying the finite experiments.

An exact normal-CDF expression needs only two cut points. Set h=sqrt(λ), assume 0≤a<1 by symmetry, and let
```
r± = log((e^(λ/2) ± sqrt(e^λ−1+a²))/(1+a)) / h.
```
Then T is the probability of (−∞,r−)∪(r+,∞) under the mixture of N(h,1) and N(−h,1) with weights (1+a)/2,(1−a)/2, minus its probability under N(0,1). The expression follows by solving the quadratic in e^(hZ); the density exceeds one outside the two roots. At a=1 only the upper crossing at h/2 is finite.

### Calibration scale at weak signal

For fixed a≠0, T(λ,a)~|a|sqrt(λ)/(sqrt(2π)); for a=0 it is ~λ φ(1), where φ is the standard normal density. The transition between these regimes is a on the order of sqrt(λ). Specifically if a/sqrt(λ)→b, then
```
T(λ,a)/λ → (1/2) E|bZ+(Z²−1)/2|
          = [(sqrt(1+b²)+b) φ(sqrt(1+b²)−b)
             +(sqrt(1+b²)−b) φ(sqrt(1+b²)+b)]/2.
```
Expand the exponential and hyperbolic terms in L¹ against a Gaussian: the first surviving terms are a sqrt(λ) Z and λ(Z²−1)/2. The errors are o(λ) when a=O(sqrt(λ)), by an integrable Gaussian exponential bound. The quadratic changes sign at −b±sqrt(1+b²); integrate its positive part over the two tails, using E[Z 1(Z>x)]=φ(x) and E[(Z²−1)1(Z>x)]=xφ(x). The same expansion with fixed nonzero a yields the linear tilt and with a=0 the quadratic tilt.

The calibration here is an explicit model input, not an assumption about available prime information. A measured tiny endpoint bias does not restore the missing first-order joint mark unless it exceeds the sqrt(λ) scale.

## Cross-problem dictionary

- [Relative-pair stability in binary broadcast](https://github.com/eliottcassidy2000/math/blob/30d494abc41d0ecac03811a4a45bf63cea05b883/research/hadamard-broadcast-relative-pair-marginal-three-halves-sharp.md): preserving single margins does not preserve which branch pays the adaptive gain. Here a signed calibration changes which likelihood term survives.
- [Power calibration at finite precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): read the calibrated mark in the same named register; it only affects the visible sector.
- [Sparsely wired tensor Smith comparison](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): two distinguishable costs can be smaller than their overlap cost. The two scales compared here are linear calibration and quadratic folded signal, not a claim about the same algebraic object.
