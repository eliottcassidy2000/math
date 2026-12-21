# The full three-power clock has an explicit weighted cutoff correction

The [weighted full-clock cancellation](./euler-collatz-three-power-clock-weighted-full-period.md) need not survive a height cutoff. Here is the exact correction at **every** three-power, jointly with the [prime-to-six wheel](./collatz-reset-jumps-fixed-wheel-equidistribution-with-mod3-clock.md). It generalizes that note's two-octave correction at 3.

Fix k≥1, L=2·3^(k−1), q coprime to 6, a residue r mod q, a unit c mod 3^k, and a Lipschitz phase test φ. Use J(M) for the unrestricted reset-jump mass in the wheel note and J_{r,c}(M) for its restriction to residues r,c. In a stationary history ending in an odd symbol let Y be the terminal height, f(Y)=φ({log₂Y})/Y, and let V be the unit from the last k odd offsets, as in Euler's formula N_t=2^t V mod 3^k. Define τ=τ_c(V) in {1,…,L} by 2^τ V=c. For an integer n let a be its least nonnegative residue mod L, and put
```
D_τ(n) = 1{a≥τ} − a/L.
```
Then for some η>0 depending on the fixed moduli,
```
J_{r,c}(M) = J(M)/(qL) + C_{r,c}
 + (1/(8q)) E[f(Y) D_τ(floor(log₂ M − log₂ Y) − 1)] + O(M^(−η)).
```
The new correction is periodic in log₂ M with period dividing L. It retains the *joint* law of real height and the terminal odd offsets, not just the marginal distribution of the residue. Nonunits c have no mass at all. Summing the correction over the L units gives zero pointwise before expectation.

## Suffix coupling and the endpoint

For each t split the fair bits at the midpoint and condition on a terminal odd. Use the same suffix for the true history and for an artificial history initialized at stationary real height and independent uniform residue mod q. The real heights couple in a positive fractional moment, and the mod-q residues couple exponentially, as in the fixed-wheel proof. With exponentially high probability the suffix contains at least k odds. On that event both histories have exactly the same V because their last k offsets all lie in the common suffix, even though the real heights may differ. Conditional on the suffix and the stationary initial height, the new residue mod q is still uniform. The resulting error in the weighted, height-truncated expectation is exponentially small in t uniformly in the cutoff: apply the same stationary interval-mass estimate as in the prime-to-six argument and the exponential bound on having fewer than k suffix odds.

In the time sum with coefficient 1/8, subtract J(M)/(qL). The summable errors contribute C_{r,c}, defined as their sum with the height cutoff removed. To bound the residual, for t beyond half of log₂ M sum the exponential error; before then the difference from removing the cutoff is O(2^t/M) because |f(Y)|=O(1/Y). This yields the asserted power error. For the remaining stationary sum, condition on (Y,V). The allowed t are 1 through n=floor(log₂(M/Y))−1 (none if n<1). Summing (1{t≡τ mod L}−1/L) across these t gives D_τ(n), since a full clock cancels. Negative n can be included in the formula with O(1/M) error from Y>M/4 and the decay of f. The cutoff term is thus unavoidable unless the weighted clock cancels at the boundary, not just over full periods.

## Fourier readout

For a nonzero integer h and ξ=2πh/L, the h-th Fourier coefficient of the displayed periodic term as a function of log₂ M is
```
0,                                                when h is a multiple of L;
(1/(8q i ξ L)) E[f(Y) exp(−i ξ(1+τ+log₂ Y))],       otherwise.
```
Indeed D_τ has cyclic first difference 1{n≡τ}−1/L. Its discrete transform at nonzero cyclic frequency is exp(−iξτ)/(L(1−exp(−iξ))). Integrating the piecewise constant extension over the unit cell cancels the denominator; the −1 shift contributes exp(−iξ). This gives a joint Fourier test for which marked offset frequencies survive a numerator cutoff. It does not assert each such mode is nonzero, and concerns the synthetic reset-jump register, not primes or a deterministic Collatz orbit.
