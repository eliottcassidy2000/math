# The exact staircase variance constant persists throughout the mesoscopic bulk

[Euler's covariance calculation](https://github.com/eliottcassidy2000/math/blob/7ac5a3da98bfe37ed4c14058bb96d509e65e9bd3/research/euler-staircase-sine-block-covariance.md) gives the additive sine-kernel variance constant when ℓ log ℓ=o(m). Alternating the **orientation** of the cross-parity entries extends it to every ℓ=o(m) in a compact bulk interval. At macroscopic length the same argument gives an explicit finite correction integral.

For a consecutive block I of ℓ indices, let N_I count occupied lengths at fair binomial time on a uniform shortest path. If I lies in a fixed compact fraction of (0,m) and ℓ→∞ with ℓ=o(m), then
```
Var(N_I)=(log ℓ + γ + log 2 + 1)/π²+o(1).
```
If its left and right endpoints divided by m converge to 0<a<b<1, put
```
H(x,y) = 4xy/(x+y)² · sqrt((1−y²)/(1−x²)),
Hbar(x,y) = (H(x,y)+H(y,x))/2.
```
Then the correction to the same sine-kernel expression is
```
−1/π² ∫_(a<x<y<b) [Hbar(x,y)−1]/(y−x)² dx dy + o(1).
```
The integral is finite; the symmetric numerator vanishes to second order on the diagonal.

## Why the alternating term matters

The [Wronskian](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) gives the exact cross-sheet kernel K_ij=2w_i u_j/(i²−j²) for active i and inactive j. The [active](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) and [inactive](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) central-binomial factors have opposite first corrections. From `c_s=(πs)^(-1/2)(1−1/(8s)+O(s^(-2)))`, uniformly in the compact bulk,
```
w_i² = (2i)/(π sqrt(m²−i²)) [1−m/(2(m²−i²))+O(m^(-2))],
u_j² = j sqrt(m²−j²)/(2π) [1+m/(2(m²−j²))+O(m^(-2))].
```
For the inactive term the pair of central-binomial arguments uses m−1; expanding that leading square root supplies the sign reversal. Multiplying shows the remainder after the leading H(i/m,j/m) in π²(i−j)² |K_ij|² is O((1+|i−j|)/m²), not O(1/m), since the displayed first corrections differ by a smooth first difference.

On a fixed odd separation r and with p the smaller index, the leading factor alternates between H(p/m,(p+r)/m) and its transpose, because which index is active flips at each p. Write it as Hbar plus an alternating multiple of D=(H(x,y)−H(y,x))/2. The function D(x,x+r/m) is O(r/m) and its x derivative is O(r/m), uniformly in the compact bulk. Pairing consecutive p across the interval of eligible p therefore bounds its alternating sum by O(r/m+ℓ r/m²)=O(r/m). After dividing by r² and summing r, the alternating correction is O(log(2ℓ)/m). The first-correction remainders sum to O(ℓ log(2ℓ)/m²).

What remains is the symmetric correction. It is O((y−x)²), so the difference from the sine variance is O(ℓ²/m²+log(2ℓ)/m+ℓ log(2ℓ)/m²). This proves the first claim and also extends the adjacent-block covariance constant by subtraction to all mesoscopic blocks with total length o(m). For the macroscopic interval, the remaining sum becomes a Riemann integral; odd separations have density 1/2, canceling the factor 2 in the variance identity. This yields the stated integral. Keeping the direction of a pair before averaging is the [marked gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction: an absolute bound on each oriented entry loses a logarithm. These are variance formulas for an abstract path experiment, not prime adjacency.
