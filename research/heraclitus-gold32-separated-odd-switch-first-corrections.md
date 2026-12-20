# First corrections for Gold32 odd-return switches at separated lengths

[Cauchy's separated-length law](https://github.com/eliottcassidy2000/math/blob/2782c0cbce2971ba38c15fdf0ce8c356e1f05daf/research/cauchy-gold32-separated-odd-return-switch-scales.md) gives the leading proportional and widely separated scales. The two regimes have different first corrections. Write R_j(q) for the j-step return of the lazy walk and ε=1−q.

## Proportional odd lengths

Let ρ=m/n be the **actual** ratio, in a compact subset of (1,∞); both indices are odd. Put
```
F_ρ(c)=1−exp(−2c)−ρ^(−1/2)(1−exp(−2ρc)),
A(c)=2c² exp(−2c)+(c/2)(1+exp(−2c))−(1−exp(−2c))/4.
```
If c_ρ is Cauchy's positive root of F_ρ, then the unique switch has
```
nε = c_ρ − [A(c_ρ)−ρ^(−3/2)A(ρc_ρ)]/[n F'_ρ(c_ρ)] + O(n^−2).
```
The error is uniform on such ratio compacts. Using the actual ratio matters: simply replacing it by its limit need not preserve the first correction.

Proof: set ε=c/j in a single odd length j and let K count inactive steps. On odd K≤j/2 the central binomial expansion gives the conditional return
```
sqrt(2/(πj)) [1+(K/2−1/4)/j + O((K+1)²/j²)].
```
The binomial tail beyond j/2 is smaller than any fixed inverse power of j for bounded c, and its second moment is bounded. Use the exact odd mass E[1_(K odd)]=(1−(1−2c/j)^j)/2 and first odd moment E[K·1_(K odd)]=(c/2)(1+(1−2c/j)^(j−1)). This yields sqrt(2πj)R_j(1−c/j)=1−exp(−2c)+A(c)/j+O(j^−2). Applying it to n,m and Taylor expanding at the positive simple zero gives the claim; Cauchy's localization and uniqueness place the switch in the required compact neighborhood.

## Widely separated odd lengths

Let m/n→∞, with n either tending to infinity or fixed. Set
```
D_n = n binomial(n−1,(n−1)/2)/2^(n−1),
e₀ = 1/[D_n sqrt(2πm)].
```
There is a switch on this scale, and every switch satisfying ε/e₀→1 obeys
```
ε/e₀ = 1 + (n−1/2)e₀ + O((n e₀)² + 1/m).
```
For n→∞ this is also
```
2 sqrt(nm) ε = 1 + (1/2)sqrt(n/m) − 1/(4n) + O(n/m+n^−2).
```
The positive one-inactive-step correction and the negative finite-n central-binomial correction can dominate in opposite regimes: their orders exchange around m≈n³. The exact D_n form works when n is fixed as well. This does not assert global uniqueness for diverging ratios.

Proof: for ε comparable to e₀, the one-inactive term gives R_n=D_n ε (1−ε)^(n−1)[1+O((nε)²)]. The other odd terms start at three inactive steps; for K≤n/2 their conditional central-binomial values relative to the one-inactive value are bounded, and the remaining binomial tail is negligible at this scale. Fixed small odd indices follow directly by their polynomial. The long walk instead satisfies
```
R_m = (2π m q)^(-1/2) [1+O(1/m+exp(−2mε))].
```
Uniformly as q→1, split the Fourier integral into neighborhoods of 0 and π. The positive endpoint is the Gaussian expansion with variance q, relative error O(1/m); the opposite endpoint is bounded by a constant times m^(-1/2)(2q−1)^m. Outside those neighborhoods the absolute multiplier is bounded below one. Since mε is comparable to sqrt(m/n), its exponential term is O((n e₀)²). Equating the short and long expansions and using (1−ε)^(−n+1/2)=1+(n−1/2)ε+O((nε)²) gives the formula after substituting ε=e₀[1+O(n e₀+1/m)]. Opposite signs at (1±η)e₀ give existence by continuity, including for fixed odd n. Finally D_n=√(2n/π)(1+1/(4n)+O(n^−2)); substituting this into the exact-normalization expansion gives the second displayed form.

## Independent numerical comparison

For n=501,m=1503, the leading nε is 0.3556710885 and the first-order estimate is 0.3551900500, versus the direct Fourier value 0.3551904602. At n=101,m=1000001 the explicit widely separated approximation gives ε=0.00004987868628 and the direct estimate is 0.00004987802889. Numerical samples are checks, not input to the proof. This is a statement about the abstract comparison model, not an elliptic rank implication.
