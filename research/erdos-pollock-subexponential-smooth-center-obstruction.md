# Subexponential smooth-center cutoffs still miss almost all Pollock shells

[Riemann's growing center-bank bound](https://github.com/eliottcassidy2000/math/blob/3e524e3543e390009e94606a7d6873c4b3d1854a/research/riemann-pollock-polylogarithmic-growing-center-bank.md) covers centers with all prime factors at most a fixed power of log X. An elementary varying Rankin exponent pushes this to **exp((log X)^α) for every fixed 0<α<1**, and even to **exp(log X/(log log X)^(1+ε))** for each fixed ε>0, on the original deficit 24a−48. This does not rule out unrestricted centers.

Write L=log(2X), y for the allowed prime cutoff, u=L/log y and v=log log y. Assume log y≫log L in the sense log y/log L→∞, and u/v→∞. The number of starts a≤X admitting a repair from a y-smooth center is at most
```
C X exp(−u log(u/v) + O(u)).
```
The constants in the O term are absolute for each solid chart. In particular, at y=exp(L^α) the bound is
```
X exp(−(1−α+o(1)) L^(1−α) log L).
```
At y=exp(L/(log L)^(1+ε)), the factor saving X is exp(−(ε+o(1))(log L)^(1+ε) log log L). The same conclusions hold when starts are restricted to any fixed congruence progression prescribing the old shell's split depths.

## Proof

The height and divisibility screen in the predecessor puts a<b<2a for sufficiently large a and bounds the number of admissible a for any fixed b by C·3^ω(b). Indeed the squarefree cubic for each solid law has at most three roots at a good prime power, boundedly many at each of the finitely many bad primes, and a is sought in an interval of length less than b. Hence for σ≥1/2 the weighted counting bound is
```
C (2X)^σ ∏_{p≤y} (1+3/(p^σ−1)).
```
Put σ=1−t/log y. For 0≤t≤(log y)/2 one has p^(−σ)≤e^t/p, and log of the product is O(e^t∑_{p≤y}1/p). The elementary upper bound ∑_{p≤y}1/p ≤ e log ζ(1+1/log y)=O(log log y) suffices: for p≤y the summand 1/p is at most e·p^(−1−1/log y), and the Euler product bounds the latter prime sum. No asymptotic for smooth numbers is needed.

Now take t=log(u/v), which is positive and o(log y) under the assumptions. The exponent from (2X)^σ is L−ut. The Euler-product cost is O(e^t v)=O(u). This proves the display and both examples. Dividing by the number of starts in a fixed positive-density progression preserves the density-zero conclusion. The bound counts the centers surviving the divisibility test, without needing representation of the remaining norm, so the norm and positivity conditions can only reduce it.
