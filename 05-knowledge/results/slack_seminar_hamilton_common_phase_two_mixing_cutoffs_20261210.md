# Common-phase Hamilton layers have two different logarithmic mixing cutoffs

December 10, 2026. A distributional strengthening of [Gauss's dense parity-corner support](gauss_dense_unit_wrap_parity_corner_20261210.md). Fix h disjoint physical swaps on a unit-wrap board. Independently in each of B labeled layers choose a uniform subset of exactly n of those h swaps, with n/h→α∈(0,1/2). The physical product keeps just their XOR word X. Its cycle count is 1+|X|, so Hamilton is X=0 (possible only if Bn is even). Put a=1−2n/h, ε_h=a^B, and compare the XOR distribution with uniform on the parity class |X|≡Bn mod 2.

- **Total variation:** if sqrt(h) ε_h→t∈[0,∞), the distance tends to 2Φ(t/2)−1. If sqrt(h) ε_h→∞, the distance tends to one. The cutoff in layer count is at log h/(−2 log a).
- **Relative probability at a single word:** if h ε_h→λ∈[0,∞) and |x|/h→β for words x in the accessible parity class, then P(X=x)/2^(1−h)→exp(λ(1−2β)). In particular on even-total subsequences the Hamilton probability has relative factor exp(λ) through its later cutoff at log h/(−log a). For even B and h ε_h→∞, that relative factor diverges.

These are statements for one fixed physical phase and independent equal-size rows; they do not apply to unrestricted random matching layers or general Cayley cycles.

## Exact Fourier law

For a readout of j fixed columns, the character expectation on one row is
```
f_j = (1/binom(h,n)) sum_l (−1)^l binom(j,l) binom(h−j,n−l).
```
For a given XOR word x of weight k, inversion over the cube gives the exact finite count
```
P(X=x)=2^(−h) sum_(j=0)^h f_j^B sum_l (−1)^l binom(k,l) binom(h−k,j−l).
```
In particular the same expression times binom(h,k) gives the full cycle-count law. Complementing the readout gives f_(h−j)=(−1)^n f_j, which accounts for the parity restriction.

## Uniform control of the Fourier tails

Think of f_j as the expected product of j sampled signs without replacement from h signs of average a. Sampling the next sign then gives
```
(h−j) f_(j+1) = h a f_j − j f_(j−1).
```
For each fixed j this gives f_j=a^j(1+O_j(1/h)), since a is bounded away from zero. More uniformly, for j≤δh with δ a sufficiently small fixed constant,
```
|f_j| ≤ a^j exp(C j²/h).
```
To see this, the quantities g_j=|f_j|/a^j satisfy g_(j+1)≤[1/(1−j/h)] max(g_j,g_(j−1)) (1+j/(ha²))≤(1+Cj/h) max(g_j,g_(j−1)). Iterate. Decrease δ so the bound also gives |f_j|≤a_+^j there for some fixed a_+<1.

In the central range r=min(j,h−j)≥δh, pair at least c_α h disjoint readout coordinates with nonreadout coordinates. Expose pair membership in the chosen n-set without exposing the orientation of a split pair. If a pair splits, its fair orientation kills the Fourier character. In the first c_α h pairs, chosen and unchosen populations stay a fixed fraction of h, so at each step the chance of a split is bounded below. This gives |f_j|≤exp(−c_α h) there.

In either cutoff window B=O(log h), apply these estimates as follows. For fixed p=1 or 2, when h a^(pB) stays bounded, the Fourier sum with multiplicities binom(h,j)|f_j|^(pB) over j≤h/2 has uniformly summable tails in j. For j≤h/(log h)^2, the first bound gives a dominating sequence C_0^j/j!, because the additional factor exp(O(Bj²/h)) there is exp(O(j/log h)). From that cutoff to δh, use log binom(h,j)≤j log(eh/j)=O(j log log h) and a_+^(pBj) to overwhelm it. In the center use 2^h exp(−c h B). These same estimates handle limits h a^(pB)→0 directly when B=O(log h); if B is larger use that increasing B only decreases all Fourier magnitudes.

## Relative and total-variation limits

For relative density on a single word use p=1, fold the paired Fourier terms j and h−j, and divide by 2^(1−h). For each fixed j, the inner coefficient divided by binom(h,j) tends to (1−2β)^j by sampling the fixed weight-k word without replacement. Thus the finite-frequency limits sum to exp(λ(1−2β)), using the uniform tails just proved. If B is even the Fourier terms at x=0 are nonnegative, and the j=1 pair alone contributes h ε_h, giving the lower statement.

For TV at the earlier window, use p=2. Compare with independent biased bits whose signs have mean ε_h, conditioned on the required parity. Their conditional Fourier values at readout size j are
```
(ε_h^j ± ε_h^(h−j))/(1 ± ε_h^h),
```
where the sign is the prescribed parity. Fold the Fourier sums as before. For fixed j and bounded positive t, f_j^B/ε_h^j→1; Parseval and the p=2 tail bound show that the two laws differ in TV by o(1). The t=0 case follows directly from the same frequency bound and uniform parity. Under uniform parity the independent-bit log likelihood has limiting law Normal(−t²/2,t²), by the binomial CLT and expansion of log(1+ε_h sign); parity conditioning does not affect that CLT, as the signed binomial characteristic factor at a parameter O(h^−1/2) tends to zero. The TV distance is the mean of the bounded continuous function (1−exp(log likelihood))_+ under the uniform law. Evaluating its Gaussian limit gives 2Φ(t/2)−1.

Finally if sqrt(h) ε_h→∞, use the sum of all output signs. It has mean h ε_h. For distinct sites their covariance is f_2^B−a^(2B)≤0 for large h, since f_2=a²−(1−a²)/(h−1) lies in [0,a²]. Its variance is therefore at most h, whereas the uniform parity sum has mean zero and variance h for h>=3. A separating threshold halfway between the means gives TV→1.

## Exactly balanced rows: a finite number of layers replaces the logarithm

If h=2m and n=m, then
```
f_(2j+1)=0,    f_(2j)= (−1)^j binom(m,j)/binom(h,2j).
```
Indeed sum the character over the choice of readout subset at one fixed half-filled row, giving the product (1−z)^m(1+z)^m. Vandermonde gives binom(h,2j)>=binom(m,j)^2. For j≤m/2, the summed reciprocals binom(m,j)^−s from j>=k are O_(s,k)(m^−sk) for fixed s>0,k>=1: the finitely many first terms have that order, and from a larger fixed j through m/2 monotonicity bounds the rest by m times a higher inverse power.

Consequently one layer has TV→1, while each fixed B>=2 satisfies the sharp estimate
```
d_TV(P_X, uniform parity) ∼ φ_normal(1) h^(1−B),
φ_normal(1)=exp(−1/2)/sqrt(2π).
```
Fold the parity-related Fourier rows. The leading density correction under uniform parity is
```
(−1/(h−1))^B * [((h−2|X|)^2−h)/2].
```
By the binomial parity-conditioned CLT, the expected absolute value of the bracket divided by h tends to E|Z²−1|/2=2φ_normal(1). The residual L² norm is O(h^(2−2B)) by summing binom(h,2j)|f_(2j)|^(2B) for j>=2, using the Vandermonde lower bound. The leading correction and the factor 1/2 in total variation give the constant.

Relative uniformity at every accessible word holds starting at B=3: the Fourier ℓ¹ remainder is O(h^(2−B)) using the same lower bound on binom(h,2j). More precisely at the Hamilton word in an even-total experiment, for fixed B>=3 the relative density is
```
1 + (−1)^B binom(h,2)/(h−1)^B + O(h^(4−2B)).
```
For B=2 it is not near 1 at all: the rows must equal, so its relative density is 2^(h−1)/binom(h,h/2) ∼ sqrt(πh/8). Thus exact half-filling collapses the two logarithmic clocks to *two layers for TV, three for pointwise relative density*, while preserving a sharp separation at the middle layer.
