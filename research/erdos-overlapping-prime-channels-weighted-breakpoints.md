# Overlapping prime channels can force uneven charging on four sites

Extend the [two-prime overlap example](https://github.com/eliottcassidy2000/math/blob/86309735e15b8d9d8c90677bb7223b09fa7b557a/research/gauss-erdos-odd-overlap-uneven-two-prime-channel-threshold.md). Let r be a product of distinct odd primes. Take m≥2 sites with the common menu {1} and one exceptional site with menu {r/p:p|r}. Fix the retained fraction. Set w=r+1, U_p=r+r/p and A_p=log F_p/(p−1), where F_p=log X/(log log X)^(2p−1). For large X, A_p decreases with p.

The exact continuous cost for the associated pair constraints, with constant errors omitted, is
```
min_{t≥max_p A_p/2} [m w t + Σ_p U_p (A_p−t)_+].
```
Here t is a log of base-prime mass, not a log of coefficient. The proof is symmetry: average the common sites, which have identical prices and constraints. Within those sites the strongest degree forces t≥max A_p/2. Each prime degree reads exactly one channel at the exceptional site, so its cheapest purchase is (A_p−t)_+. Composite degrees impose no additional constraint by the [minimal-degree rule](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md). The optimal breakpoint is the first t at or above the lower endpoint for which the total price of channels with A_p>t is at most mw. If a slope is zero there can be a whole interval of optima. Constant errors in the pair constraints change the optimum by O(1), since adding a fixed amount of common mass meets their unperturbed quotas.

## Four-site example

Take primes 11,13,17, r=2431, and m=3. Initially all three exceptional prices sum to more than 3w. After the degree-17 channel drops out, U_11+U_13<3w. Also A_17>A_11/2 for sufficiently large X, because 1/16>1/20. Thus the optimum is t=A_17. Each common site exceeds half the strongest quota, while the exceptional site pays nothing into degree 17.

Explicitly the optimum is
```
U_11 A_11 + U_13 A_13 + (3w−U_11−U_13) A_17
= (1326/5) log F_11 + (1309/6) log F_13 + (1013/8) log F_17.
```
Indeed (w,U_11,U_13,U_17)=(2432,2652,2618,2574) and 3w−U_11−U_13=2026; equivalently, the marked product satisfies
```
∏ A_i ≫ F_11^(1326/5) F_13^(1309/6) F_17^(1013/8).
```
For a direct certificate distribute normalized weights U_11/3, U_13/3 and 2026/3 on the edges from each common site to the exceptional site for the three degrees. Each common site uses capacity exactly w. The exceptional degrees 11 and 13 saturate capacity, while 2026<2574 on degree 17. The resulting lower bound remains valid outside the polylogarithmic coefficient box by taking its fixed exponent above the sum of these three powers. This proves a four-site uneven split with odd degrees only, but only for the marked packing, not an integer realization or a pointwise Erdős solution.
