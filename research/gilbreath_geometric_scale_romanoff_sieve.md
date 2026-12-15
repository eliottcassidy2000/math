# Geometric scale rays: a Romanoff sieve for actual prime tents

The surviving power-of-three wheel ray is a **fixed-base exponential** family, not the prime-root polynomial family. The [joint wheel certificate](https://github.com/eliottcassidy2000/each-problem/commit/d226846c170f324f731564dec978ef5358690a3d) ensures feasible local marks, but does not bound actual prime occurrences. A Romanoff-type divisor argument supplies a uniform upper bound and also explains why geometric-clock singular-series weights cannot in general be multiplied wheel by wheel.

Fix a base b≥2, a finite dictionary of nonnegative integer half-gap shapes z of length n and positive sum, and constants C>0 and 0≤β≤1. Count actual consecutive odd-prime packets ending by X with half-gaps m+b^e z_i, where e≥1 and 1≤m≤C(1+b^e)^β. The unconditional count is
```
O( X (log log X)^(1/(1+β)) / (log X)^((n+1)/(1+β)) ).
```
In particular, for bounded translations on the pure 3^e ray the width-thirteen mod-five and width-seventeen mod-seven bounds are O(X log log X/log^14 X) and O(X log log X/log^18 X). Implied constants depend on the fixed dictionary, base, and restrictions. This is an occurrence upper bound, not an existence theorem, and does not cover arbitrary scales.

## Uniform divisor moments along the exponential axis

For a fixed real A>0 write (N/φ(N))^A=Σ_(d divides N) g_A(d). The coefficients are nonnegative, squarefree multiplicative, and g_A(q)=(1−1/q)^(-A)−1=O_A(1/q) on primes q. The [Romanoff order grouping](https://www.sciencedirect.com/science/article/pii/S0022314X03002191) supplies the key convergent majorant; here is a weighted version. For (d,b)=1 write o(d)=ord_d(b), taking o(1)=1. If o(d)≤u, all prime divisors of d divide H(u)=∏_(j≤u)(b^j−1), with log H(u)=O_b(u²). Therefore
```
Σ_(o(d)≤u) g_A(d) ≤ ∏_(q divides H(u))(1+g_A(q)) ≪ (log(2u))^A.
```
For primes up to u² use Mertens' product bound; there are O_b(u²) prime factors beyond u² and their total reciprocal sum is bounded. Dyadic summation gives Σ_d g_A(d)/o(d)<∞.

For fixed a,c>0 and 1≤m≤exp(C₀E), average N_e=a m+c b^e for 1≤e≤E. The finitely many primes dividing bc cost only a bounded factor. Primes q>E³ dividing N_e cost a uniformly bounded factor as well, since log N_e=O(E) and each reciprocal is at most E^−3. Expand the remaining finite product. For any d in the expansion the congruence d|N_e is impossible or picks a single exponent class modulo o(d). If o(d)≤E the average contribution is at most 2g_A(d)/o(d). If o(d)>E it is at most g_A(d)/E. The total of the latter contributions is O((log(2E))^A/E), since summing g_A over all subsets of primes q≤E³ gives Mertens' product. Thus all fixed moments are bounded uniformly in m. This argument does not assume independence of orders or residues.

## Apply the tuple sieve

Each positive pair difference of the n+1 reconstructed labels is a m+c b^e with a>0,c≥0 fixed. For c>0 use the exponential-axis moment; for c=0 use the bounded moments of N/φ(N) over the m-axis (the same divisor expansion gives this after summing 1/d). Hölder and the usual singular-series bound by a product of pair-divisor weights give total singular weight O(M E) over m≤M and e≤E, whenever M≤exp(O(E)). For span at most Y, it is enough to take M=O(Y^β) and E=ceil(log_b Y), satisfying that condition. The [uniform Selberg tuple upper bound](https://www.ulam.ai/research/erdos852.pdf#page=2) therefore counts at most O(Y^β log Y + X Y^β log Y/log^(n+1) X) short packets: ignoring consecutiveness can only increase this part of the count. Long consecutive packets number at most nX/Y, since each raw gap contributes at most n times to the summed spans. Balance using
```
Y=(log X)^((n+1)/(1+β)) / (log log X)^(1/(1+β)).
```
The polynomial shape-count term is negligible. This is the geometric counterpart of the [prime/power-scale sieve](https://github.com/eliottcassidy2000/math/blob/5fe613474870932fcc37dcddcf233a803b2ca4e6/research/nemenyi_gilbreath_consecutive_tents_prime_and_power_scale_sieve.md), not a substitution of an infinite degree into its polynomial proof.

## Wheel dependence is visible even on two marks

For b=3 the pair difference 1+3^e vanishes mod 7 exactly at e=3 mod 6 and mod 19 exactly at e=9 mod 18. The latter implies the former. Their joint frequency is 1/18, not the product 1/108. The correct finite joint clock is the common exponent modulo the lcm of the wheel orders, rather than separate uniformly sampled scales. Any use of these local weights as an actual prime-occurrence model would require separate prime-count input.
