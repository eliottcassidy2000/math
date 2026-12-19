# The sharp positive cost of repairing a mod-four Smith obstruction

In the all-but-one comparison model, let D≥2, n=D+1, r=∏p_i for distinct odd primes, and S=Σp_i. The original remainders p_i have columns J−I and respective costs r+p_i. The [neutral repair theorem](https://github.com/eliottcassidy2000/math/blob/fae65bd7a06dcc871596e4d1db1e8ece997b28f1/research/erdos-ramification-one-remainder-smith-repair-parity.md) rules out any new tight physical column when 4|D. We price the best *strictly positive* repair, keeping the fractional optimum unchanged.

Clear the input denominators on the declared grid L=lcm(p_i−1) and set u_i=L/(p_i−1), U=Σu_i and t₀=U mod D in {0,…,D−1}. Assume the primes are sufficiently large and close that the original primal and dual are strictly positive and each dual price y_i=(r+S)/D−p_i exceeds 2. Also require (D−1)(r+S)/D<r−2. These size conditions hold for any fixed D and sufficiently large close primes.

**For 4|D and t₀>0, every integer repair obtained by adding legal remainders without decreasing the fractional LP value costs at least 2t₀/D above the old value. There are prime banks for every such D where one new column attains equality.** The premium is in the cleared LP's objective units; divide it by L to return to the normalized unit scale.

## Lower bound, even with many columns or overcoverage

Strict positivity of the old primal means a negative reduced-cost column would strictly improve the fractional optimum, by moving in its direction and adjusting the original coordinates. Thus all added columns of an admissible repair have nonnegative reduced cost. For any feasible integer solution its excess cost over the previous fractional value is exactly
```
Σ_i y_i·(coverage_i−u_i) + Σ_s (r+s−y·v_s)·mass_s.
```
Overcovering any row pays more than 2 since all quantities of coverage and demand are integers. A column missing at least two obligations also pays more than 2 per unit, because its dual value is at most (D−1)(r+S)/D<r−2. Both exceed 2t₀/D.

It remains to consider exact coverage using only all-but-one and full columns. Each all-but-one column contributes D to the sum of coverages, so full-column mass is congruent to U mod D and must be at least t₀. The price of a full column is measured against (r+S)/D. For D divisible by four, r+S≡2 mod 4, regardless of the odd prime choices. Thus among integer remainders above that fractional price, every legal full column costs at least 2/D extra. Their total premium is at least 2t₀/D, as claimed. No count of added columns weakens this argument.

## Attainment for every D divisible by four

Take all primes p_i≡−1 mod D. Then r+S≡−2 mod D, so
```
s_+ = (r+S+2)/D
```
has the minimal positive premium 2/D. Choose the primes large in two disjoint narrow bands, D primes in the lower band and one in the upper, so (S+2)/n lies strictly between the bands and (S+2)/p_i is within one of n. These choices are available by the same fixed-progression prime number theorem used in the [neutral repair construction](https://github.com/eliottcassidy2000/math/blob/fae65bd7a06dcc871596e4d1db1e8ece997b28f1/research/erdos-ramification-one-remainder-smith-repair-parity.md). Then no p_i divides S+2, hence s_+ is coprime to r (and plainly lies in 1,…,r−1). For odd primes dividing D, all p_i−1 are congruent to −2 and invertible, so all u_i are congruent and nonzero. At 2 they are all odd since p_i≡3 mod 4. Thus U is coprime to D and the old denominator is exactly D.

Narrow the relative spread as in the neutral construction to ensure U−D max_i u_i≥D−1. For completeness, if δ=max(p_i−1)/min(p_i−1)−1<1/(2D), then q=L/max(p_i−1)≥1/δ by using two distinct inputs in the LCM, and U−D max u_i≥(1−Dδ)q>D−1. Assign t₀ units to s_+, and (U−t₀)/D−u_i to each old column. All are nonnegative integers, all demands are exact, and the premium is exactly 2t₀/D. The fractional value does not change, since the old solution is still available and the new column is strictly above its dual price.

At D=4 use (1019,1031,1039,1051,1063), L=1685635525350 and s_+=304876806078007. The least residue t₀ is one; the old masses in the repaired solution are (371392134,390683364,403296384,421855542,439995284). Exact substitution gives the **1/2** premium in cleared units. This is an LP lattice repair, not a realization by actual nearby integers.
