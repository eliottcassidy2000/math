# Exact density of the cap-three scaling law relative to biased bits

Let μ be [Neményi's switching-bit law for cap-three gate count increments](https://github.com/eliottcassidy2000/math/blob/3247b95f0f6263e84320fdbce4f754e23db08965/research/gilbreath-cap-three-nondyadic-singular-scaling-law.md) and let ν be the ordinary independent-bit law with one-probability 2/3. Both are singular relative to length measure. Relative to each other they are **equivalent**, with an explicit density.

For a binary word w of length m, let S_i count its ones through position i, with S_0=0. Its exact cylinder ratio is
```
μ([w])/ν([w]) = sum_{i≤m : w_i=0} 2^(−S_(i−1)) + 2^(−S_m).
```
Indeed a switch at a zero i gives joint word probability 3^(−i) times the ν-probability of the suffix, while the ν-probability of the prefix through i is 3^(−i) 2^S_(i−1). Not switching by m gives probability 3^(−m). Thus on infinite addresses
```
dμ/dν = R = sum_{i : w_i=0} 2^(−S_(i−1)).
```
This follows directly by summing the individual nonnegative switch densities: each ith term has integral (1/3)(2/3)^(i−1), totaling one. In particular this is not merely a pointwise martingale limit with unspecified mass loss. The density is finite almost surely because its mean is one, and positive almost surely because the address contains a zero. These prove equivalence.

Under ν, let Z_j be the zero-run length before the (j+1)st one, following the jth one (or the start for j=0). These are independent geometric variables with P(Z_j=z)=(2/3)3^(−z). Hence R=Σ_(j≥0)2^(−j)Z_j, mean 1, variance 1, and
```
Eν e^(tR) = product_{j≥0} 2/(3−exp(t/2^j))       (0≤t<log 3).
```
The product converges because its log tail is O(Σ2^(−j)); it diverges at and above log 3 already from Z_0. The variance is Σ 4^(−j) Var(Z_j)=(4/3)(3/4). All moments are finite but the density is not bounded, since R≥Z_0.

Once a fixed address sees its first zero, its length-m cylinder ratio is bounded below by the fixed contribution of that zero, and above by m+1. Therefore all non-all-ones addresses have identical lower and upper dyadic cylinder exponents under μ and ν. At the all-ones address, by contrast, μ([1^m])=3^(−m) whereas ν([1^m])=(2/3)^m. For μ-almost every address the dyadic local dimension is −(1/3)log₂(1/3)−(2/3)log₂(2/3), by equivalence and the frequency law under ν. The exact word identities are symbolic checks valid at every depth. None of these statements models the distribution of actual prime gates.
