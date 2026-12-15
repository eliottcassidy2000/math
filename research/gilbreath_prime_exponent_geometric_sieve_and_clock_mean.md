# Prime exponents on a geometric tent ray

The [Romanoff sieve for fixed-base exponential scales](https://github.com/eliottcassidy2000/math/blob/cd264b583ec88b35e6137bfd69b73987dde520b4/research/gilbreath_geometric_scale_romanoff_sieve.md) gains a further factor when the **exponent e** in s=b^e is prime. This is different from asking for a variable prime base in s=t^d. The same estimates identify an exact mean of singular-series weights on the shared exponent clock.

## Actual consecutive-prime upper bound

Fix the base b, finitely many n-gap nonnegative shapes z of positive sum, C>0 and 0≤β≤1. Write k=n+1. Count consecutive odd-prime packets ending by X with half-gaps m+b^e z_i, m≤C(1+b^e)^β and e prime. Then
```
O( X/log^(k/(1+β)) X · (log log X / log log log X)^(1/(1+β)) ).
```
For bounded translations this gains a full log log log X in the denominator over all integer exponents. It is an upper bound, not a prime occurrence or a proof of Gilbreath.

Here is the moment modification in detail. For N_e=a m+c b^e with a,c>0 fixed and m≤exp(O(E)), expand (N_e/φ(N_e))^A in the nonnegative squarefree coefficients g_A(d) of the preceding note. Discard fixed primes dividing bc at bounded cost and truncate primes at E³ at uniformly bounded cost (log N_e=O(E)). A surviving d imposes either no solution or a single exponent class mod o=ord_d(b). At o≤√E in a reduced class, [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) bounds the number by O(E/(φ(o) log E)). The total main contribution is O(E/log E): the same dyadic order grouping as before gives Σ_d g_A(d)/φ(ord_d(b))<∞, using o/φ(o)≪log(2o). In a non-reduced class, the prime exponent must be a prime divisor of o, giving at most O(log E) terms. At o>√E there are only O(√E) exponent choices even without primality. Multiplying these two errors by Σ g_A(d) over divisors supported on primes ≤E³, which is O((log E)^A), makes both errors negligible compared with E/log E. This proves all fixed divisor moments on average over **prime e**, uniformly in m.

If the span is at most Y, take M=O(Y^β) and E=ceil(log_b Y), and apply Hölder to all label pair differences. The constant-in-e differences are handled on the m-axis by the ordinary divisor moment. The total singular weight is O(M E/log E). The number of parameter pairs has the same bound by PNT. The [uniform tuple sieve](https://www.ulam.ai/research/erdos852.pdf#page=2), allowing intervening primes just for this part, gives O(Y^β log Y/log log Y · (1+X/log^k X)). The long-span count is at most nX/Y because the packets are consecutive. Balance by taking
```
Y = log^(k/(1+β)) X · (log log log X / log log X)^(1/(1+β)).
```

## The singular-series mean uses a compatible exponent clock

Now fix translations as well as shapes; one can average a product of finitely many such weights using the same b^e. For a finite prime cutoff y take L_y=lcm_(q≤y,q∤b) ord_q(b). At q|b the scale is zero modulo q for every e≥1. Average the truncated product over e mod L_y: uniformly over all residues for integer exponents, or uniformly over the reduced classes for prime exponents by the PNT in the fixed modulus L_y. The resulting finite means converge as y→∞, and their limit is the mean of the full singular series (or of the product). They are **not** generally products of the separate wheel means.

To justify passing through the infinite product, exclude all small primes and the finitely many primes dividing a nonzero constant pair difference or the base. The logarithmic absolute tail is bounded by O(Σ_(q>y)q^−2 + Σ_(q>y dividing a nonconstant pair difference)q^−1). For q≤E³ with order at most √E, the mean of the second term over prime exponents is bounded by the convergent tail Σ_(q>y)1/(q φ(ord_q(b))) and a negligible non-reduced error as above. For q≤E³ of larger order, the crude exponent count gives O(√E) per prime and hence o(1) after dividing by π(E) and summing reciprocal primes. For q>E³ each pair difference has log size O(E), giving a uniform O(E^−2) tail. For integer exponents use the same argument with o in place of φ(o). Uniform second moments from the pair divisor estimates and Hölder upgrade the resulting convergence in probability to convergence in mean. Zero factors occur only at finitely many small primes and are retained throughout.

For a literal dependence between primes on the **prime-exponent** clock, take b=3 and the pair difference 130+3^e. The two event classes at 7 and 19 are e≡1 mod6 and e≡1 mod18, respectively. Among prime exponents their frequencies are 1/2 and 1/6, but the joint is 1/6, twice the product. This differs from the [polynomial prime-root means](https://github.com/eliottcassidy2000/math/blob/f5de377e9f0098c4e60e802ba3d2277b2062069d/research/gilbreath_prime_power_singular_series_concurrency_pullback.md): on the exponential clock common divisors of multiplicative orders glue some wheel classes together. The mean is about arithmetic weights only.
