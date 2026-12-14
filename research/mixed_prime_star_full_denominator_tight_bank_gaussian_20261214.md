# Tight prime banks keep the Gaussian star law at full denominator

The [diffuse Gaussian law](https://github.com/eliottcassidy2000/math/blob/971ec18346f911d2b045e61924383bc8b23f1818/research/ramanujan_mixed_prime_star_diffuse_gaussian_cost_20261214.md) gives the unconstrained singleton-star optimum. The constraint that the numerator be odd could in principle move the selected center. Here is one infinite family where the constraint changes neither the Gaussian term nor the next, largest-element term.

**Theorem.** Let p₁<⋯<p_s be distinct primes in [M,M+W] with s≥6. Write S=Σp_i, Q=Σp_i² and D=2^(s−1). If sW<M, the cheapest same-sign singleton star of reduced denominator D has normalized cost
```
S/2 + sqrt(Q/(2π)) + M + O(sW + M/sqrt(s)).
```
The implied constant is absolute. In particular, sW=o(M) gives the displayed third term with o(M) error. This is a constrained optimum within same-sign singleton stars, not a bound for arbitrary discrepancy arrays or unrestricted Erdős #600.

**The local parity certificate.** For a uniformly random subset I set R=Σ_I p_i−max_I p_i (zero for an empty I). Let L(c)=Σ_I min(c,R(I)). The [sitewise singleton-star cost](https://github.com/eliottcassidy2000/math/blob/430969c05a05fa563281ffde059c002904f3073b/research/mixed_prime_linear_budget_full_denominator_singleton_shifts_20261214.md) is C(c)=S+c−L(c)/D, so full denominator is equivalent to odd L(c). Its second difference at h≥1 is minus the number of residuals equal to h. If that count is odd, exactly one of c=h−1,h+1 is eligible.

Choose an integer k of parity opposite to s within one of s/2−1, and put h=p₁+⋯+p_k. The least sum of k distinct sheet primes is attained by exactly this retained subset. The cardinality bands are disjoint under sW<M: a j-term sum is at most jM+jW < (j+1)M for j≤s. Hence a residual equal to h must retain these k primes, and can drop any one of the s−k larger primes. This gives odd multiplicity. The certificate only needs to recover the retained *cardinality* from h, not the original subset generally. For example a congruence tag works too: if all primes have the same unit residue mod an integer m>s, the residue determines retained cardinality without a disjoint-band hypothesis. Under that tag and W=o(M/√s), the same eligible center is within o(√Q) of S/2, so the diffuse Gaussian law and the 1-Lipschitz cost retain the first two terms at full denominator. Indeed, every unconstrained median is S/2+o(√Q) by the same normalized limit, and h differs from S/2 by O(M+sW).

**Cost to third order in the tight regime.** Replace all weights by M on the same uniform subset. Denote the resulting cost by C₀; as functions of c, |C−C₀|≤3sW by the formula for C and the Lipschitz property of min. In that equal-weight comparison, K=|I| is fair binomial and R₀=M(K−1)₊. If the plus is omitted, the only change is when K=0, affecting the mean absolute deviation by at most M·2^(−s). The optimal continuous center of M(K−1) is any median, one of which is M(s/2−1). The exact variance-scale contribution is
```
E|K−s/2| = (s/2) 2^(−(s−1)) binom(s−1,floor((s−1)/2))
         = sqrt(s/(2π)) + O(1/sqrt(s)).
```
The first equality telescopes the binomial masses via (2j−s) binom(s,j)=s[binom(s−1,j−1)−binom(s−1,j)]; the second is Stirling. Also E R₀=M(s/2−1+2^(−s)). Using C₀(c)=sM−E R₀+E|c−R₀| gives the displayed optimum with S,Q replaced by sM,sM².

The eligible c found above lies within M+1+sW of M(s/2−1). Under sW<M, replacing it by h₀=kM±1 of the same sign choice changes C₀ by O(sW). At distance ≤M+1 from a binomial median, moving the center changes the mean absolute deviation by O(M/√s): at most a bounded number of central binomial atoms intervene, each of mass O(1/√s), so the one-sided slope from the median is O(1/√s) throughout that segment. This proves the upper bound at an eligible center. The unconstrained minimum of C₀ minus 3sW gives the matching lower bound. Replacing sM and sM² by S and Q costs O(sW).

For an exact finite check, take the first s members of {100003,100019,100043,100049,100057,100069,100103}, s=4,5,6,7. Direct residual counting gave odd multiplicities 3,3,5,5 at the chosen first k-prime sums, with h+1 eligible in all four cases. There are tight banks at arbitrarily large rank: for each fixed s choose M large enough that [M,(1+s⁻²)M] contains at least s primes by the prime number theorem ([NIST §27.2](https://dlmf.nist.gov/27.2)). No uniform short-interval theorem is used. The argument does not resolve parity proximity for the first s primes.
