# The first correction for the separated odd-return switch

In [Gauss's separated regime](https://github.com/eliottcassidy2000/math/blob/1123af20b5b72e81c5a755b3a9d857bf99edb21a/research/gauss-gold32-widely-separated-odd-switch-global-uniqueness.md), the unique tie is at inactivity ε∼1/(2√(nm)) for odd n,m→∞, m/n→∞. Keeping the exact one-zero-step mark rather than replacing it with its Gaussian limit brings out a second scale. Set
```
a_n = n·binom(n−1,(n−1)/2) / 2^(n−1),
ε0 = 1/(a_n √(2πm)),    ρ = √(m/n).
```
Then the interior switch satisfies
```
ε* = ε0 [1 + (n−1/2)ε0 + O(ρ^(−2))].
```
The constant in the remainder is absolute as ρ→∞. In particular for n→∞ the relative excess over ε0 is (1+o(1))/(2ρ). Using the uncorrected Gaussian proxy for a_n can obscure this excess when ρ≫n.

## Separate the two error sources

The existing root bracket puts b=ε√(nm) in a fixed compact subinterval of (0,∞). At the short end the count of inactive steps must be odd. Its J=1 contribution is exactly a_n ε(1−ε)^(n−1). For J odd and 3≤J≤3n/4 the ordinary walk contribution conditioned on J is O(1/√n), and Pr(J≥3)≪(nε)^3. For the remaining J≥3 with J>3n/4, mark three of the inactive positions and apply a binomial tail to the others. For n≥12 this gives O((nε)^3 e^(−cn)); for the finitely many smaller n the same O((nε)^3/√n) bound follows by increasing the constant. Thus
```
R_n(ε) = a_n ε [1−(n−1)ε + O((nε)^2)].
```
At the long end the Fourier integral on the positive lobe has a Gaussian expansion with relative error O(1/m) uniformly for ε≤1/4. Indeed the logarithm of the Fourier base near zero is −(1−ε)θ²/2+O(θ⁴), with a uniform negative quadratic majorant and a uniform gap away from zero. The negative lobe has opposite sign at odd lengths and contributes at most O(m^(−1/2)(1−2ε)^m), by the same quadratic majorant at π. Hence
```
R_m(ε)= (2πm)^(-1/2) [1+ ε/2 + O(ε²+1/m+exp(−2mε))].
```
On the root bracket nε=O(ρ^(-1)), mε≫ρ, and 1/m≤ρ^(-2). Equating the two expressions gives ε/ε0=1+(n−1/2)ε+O(ρ^(-2)), permitting ε0 in place of ε in the linear term. The correction is the sum of a short-walk exclusion of a second idle position in the one-idle contribution and the long-walk variance correction. This uses no elliptic rank premise.

The same local bracket and expansion apply to a fixed odd short length (in that case the leading clock is exactly a_n, not an approximation by √(2n/π)). For example n=1 gives ε*=1/√(2πm)+1/(4πm)+O(m^(-3/2)) for the root in that bracket.
