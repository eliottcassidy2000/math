# A finite-lookahead and defect-tolerant bound for Collatz's Fibonacci seam

Combine [Ramanujan's mod-3 Fibonacci language](https://github.com/eliottcassidy2000/math/blob/dc87aebfd97b84139451de9317cf4791fabf5400/research/ramanujan_collatz_mod3_persistent_golden_language.md) with [the recursive short-interval orbit bound](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) and [the independent prefix-injection proof](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md). Throughout, use shortcut time and either fixed sign. A word is golden if the zero gap between any two successive 1s is even; leading and trailing zeros are unrestricted.

**Theorem.** Set a=log_3 2 and h=((1+a)/2) H_2((1-a)/(1+a))=0.6291274359... . There is a universal K such that, in every interval of length L≥2, any one nonrepeating positive-magnitude orbit on either rail has at most
```
O(L^h / sqrt(log(2L)))
```
states whose next ceil(K log_2^2(2L)) shortcut symbols form a golden word. In particular this holds on any indefinitely marked mod-3 tail. The bound is on one trajectory, not on all candidate seeds. It also works on a primitive cycle with occupancy counted by distinct states.

[Ramanujan independently proves the same exponent for each single finite or infinite marked block](https://github.com/eliottcassidy2000/math/blob/312024453a59e239b2c867f51d0d05c1ca28d3e8/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md). The distinction here is that the eligible states can lie in arbitrarily many different stretches of the same orbit. We do not sum an estimate for each stretch. The same finite-certificate argument permits actual defects, as below.

## Critical monomer count

For a length k word with o≥2 ones and Z=k−o zeros, write the o−1 internal zero gaps as pairs with total u, and put the other Z−2u zeros in the two end runs. The exact count is
```
N(k,o)=sum_(u=0)^(floor(Z/2)) (Z−2u+1) binom(u+o−2,o−2).
```
In the high cohort o≥a k−d for fixed d, successive binomial terms read from the top fall geometrically: the downward ratio is u/(u+o−2), bounded strictly below 1 uniformly for large k. The end factor grows only linearly with distance from the top. So N(k,o) is at most a constant times its largest binomial coefficient B_o=binom(floor((k−o)/2)+o−2,o−2). Along each parity class of o, increasing o by two decreases u by one. Writing n=u+o−2, the ratio B_(o+2)/B_o=(n+1)u/((o−1)o) is uniformly bounded below one in this range (it tends to (1−a²)/(4a²)<0.4 at the left endpoint, and decreases asymptotically thereafter). The ceiling offsets are bounded, and Stirling at the first term on each parity class gives
```
sum_(o≥a k−d) N(k,o) = O_d(2^(hk)/sqrt(k)).
```
The exponent here is a high-odd tail, not log_2(phi), which counts all golden words. Counting monomers and dimers without marking the odd count loses this improvement.

## Fixed-time injection, keeping a finite certificate

For an interval of length L take k=floor(log_2 L). Each high word has at most three representatives in the interval because its starts are a single residue mod 2^k. This supplies O_d(L^h/sqrt(log(2L))) high states.

The endpoints of low words with fixed o=floor(a k−d)−j lie in one translated interval of length at most L*3^(−d−j)+C L^gamma+2, gamma=log_2(3/2). Indeed their multipliers coincide and the additive carry has absolute value bounded by (3/2)^k. The k-step iterate is injective on the named orbit. Choosing d large makes all these intervals at most L/2 for large L, with integer rounding absorbed by the constant. If a starting state has a golden certificate of length D(L)=ceil(K log_2^2(2L)), its endpoint still has at least D(L)−k golden symbols: the language is closed under taking factors. For any L'≤L/2 and large enough fixed K, D(L)−k≥D(L'), since the two squared base-two logs differ by at least 2 log_2(2L)−1 before multiplication by K. This is the point where loss of some future certificate is charged instead of silently demanding infinite persistence.

Let F(L) be the uniform capacity for states certified for D(L), and f(L)=L^h/sqrt(log(2L)). Pick gamma<eta<1. The O(log L) low cohorts with linear length at most L^eta together cost at most the induction constant times O(log L) f(C' L^eta)=o(f(L)). For the remaining cohorts the carry is negligible compared with the linear length, and f(L_j)/f(L)≤C_eta(2*3^(−d−j))^h. Select d so their sum is below one half. The smaller cohorts cost less than another fourth for large L. The high cohorts and bounded L are absorbed in the induction constant. This proves the finite-lookahead claim without any variable-time collision assumption.

## Allow failures without splitting the orbit into blocks

A defect is an odd internal zero gap (an even odd-to-odd step length). For a k-bit word with o ones and exactly r defective gaps, delete one zero in each defective gap. The resulting golden word has length k−r and the same odd count, and the deleted gaps are an independent choice of r of the o−1 named internal gaps. The exact coefficient is binom(o−1,r) N(k−r,o). For o=1 use N(k,1)=k, and the all-zero word has no defects. Direct enumeration of all 262,142 words through length 17 confirms the coefficients.

1. **Up to R failures.** If we allow at most a fixed R defects over the lookahead D(L), the same orbit-wide bound is O_R(L^h (log(2L))^(R−1/2)). For the high-word term sum r=0,…,R using binom(o−1,r)≤k^r and o≥a(k−r)−d. For the induction replace f(L) by the new bound; logarithm ratios remain uniformly bounded at comparable logarithmic scales. A suffix still has at most R failures.

2. **A positive local density.** Fix 0<delta<1/(1+2^h) and R≥1. Require that *every contiguous subword* of the certified lookahead have at most delta times its length plus R defects. This permits short faults separated by sufficiently long clean portions; it is a local envelope, not just an average on the whole certificate. The condition survives passage to factors. Put h_delta=h+H_2(delta)−h delta. The orbit-wide bound is
```
O_(delta,R)(L^h_delta / log(2L)).
```
For the high words use binom(o−1,r)≤binom(k,r) and the length-(k−r) high-tail estimate. The sum of binom(k,r)2^(−hr) over r≤delta k+R is geometric up to a constant times the last term: the backward ratio is 2^h r/(k−r+1), uniformly below one for large k. Stirling supplies the second factor 1/sqrt(k), since k−r is comparable to k. The low-cohort induction is unchanged except for the new h_delta and the ratio of logarithms. For delta=0.01 this gives h_delta=0.7036292975... . It remains better than the unrestricted power 0.949955527... even with genuine seam losses.

Neither extension requires that the image remain in the same marked stretch. It requires only that it still has the requisite shorter certificate. Compare [Turing's time-grouped first crossings](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) for complementary logarithmic improvements without a seam restriction; no ballot gain is assumed here.

## Escape implication, not an exclusion

For a nonrepeating orbit with an eventually persistent mod-3 seam, apply the bound to a suffix. The [signed table comparison](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) gives height comparable to its bare multiplier A_t. Consequently A_t > t^b at density-one times for every b<1/h=1.5895030844... . At b=1/h, the same statement holds for t^b(log t)^z with z<1/(2h). This follows by counting exceptions up to N below height O(N^b(log N)^z); exponent h makes the count o(N). Occasional marks without long certificates need not satisfy this sharper bound. Neither this theorem nor the finite certificate forces a divergent orbit to keep the seam.

The structural transfer is the [sparse-exception charging card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md): small branches buy a smaller budget, exceptional words pay once, and the input property must be checked after each transfer. Here the spendable resource is suffix length, not height identity or an unidentified extra Collatz branch.
