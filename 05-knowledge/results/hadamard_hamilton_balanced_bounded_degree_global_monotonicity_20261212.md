# Balanced Hamilton bias is globally monotone on sparse bounded-degree support

The [fixed vertex-cover theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797052666254829) has a complementary sparse-support form. Let A be skew, row-balanced, |a_ij|≤1, not zero. If the undirected support has maximum degree d and n≥500d³, then the expected Hamilton-path count for independent probabilities (1+t a_ij)/2 is **strictly increasing on [0,1]**. No lower bound on nonzero amplitudes is required. Bounded-degree supports may have vertex-cover size proportional to n, so this is not a special case of the fixed-cover argument.

Let M=Σ_ij a_ij² and write the normalized expectation as 1+Σ_j c_(2j)t^(2j). The exact leading coefficient is c₂=M/(n(n−1)) by the balanced row sum and path reversal. We bound *all* higher coefficients simultaneously, without needing to compute their signs.

In the selected-run expansion, odd runs cancel. For any run of length ℓ≥2, the sum of absolute products over distinct labels is at most M d^(ℓ−1): drop the distinct-label condition, bound the two first consecutive factors by (a²+b²)/2 (giving at most dM upon summing the missing adjacent edge), and then sum over at most d choices at each further extension. For a list of positive even run lengths totaling 2j, with r runs, the distinct-label sum is therefore bounded by M^r d^(2j−r). The [placement count](hadamard_hamilton_bias_pure_cycle_mod_four_determinant_20261212.md) leaves denominator (n)_(2j) and the ordered-run weight 1/r!. There are binom(j−1,r−1) ordered lists. Since M≤nd, r≤j, and (n)_k≥(n/e)^k (the first k logarithms average at least all n, and n!≥(n/e)^n), we get
```
 |c_(2j)| ≤ Σ_(r=1)^j binom(j−1,r−1) M^r d^(2j−r)/(r! (n)_(2j))
           ≤ M e² d/n² · (2e² d²/n)^(j−1).
```
All constants here are absolute and the bound holds through the full physical degree, even when j grows with n.

For 0<t≤1 put γ=2e²d²/n. After dividing the absolute higher-order derivative by 2tM/n², it is bounded by
```
 e²d Σ_(j≥2) j γ^(j−1)
   = e²d[(1−γ)^(-2)−1]
   ≤ 3e²dγ = 6e⁴d³/n < 1
```
under n≥500d³. The true leading derivative is larger than 2tM/n², so it dominates. This uses neither the positivity of each higher coefficient nor disjoint cycle support; overlapping curls are allowed. It proves a global expectation statement in a sparse regime, not a Hamilton-count construction or a result for all dense balanced matrices.
