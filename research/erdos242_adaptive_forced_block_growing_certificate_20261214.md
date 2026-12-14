# Adapt the forced block to the input: an increasing log exponent without factoring

The [large-port two-test calculation](https://github.com/eliottcassidy2000/math/commit/0e7c399e3e584072d1540685964624fd09a7e5d5) used the same hard progression p≡1 mod 840 to force F=gcd((q+1)/4,210). The two tests themselves do not require a square forced block or require p to be 1 modulo its underlying primes. Reading p's phase before choosing the block makes the same method certify all progressions p≡1 mod 4, with a growing rather than fixed log power. This is a constructive residue certificate, not a claim to beat the [growing-bank factor-sieve estimate](https://github.com/eliottcassidy2000/math/commit/d8ee1aecb6bc3c66a94536dbd18e204d91f2b712) for actual decomposition failures.

Fix a positive real cutoff Y and put, for Y large,

    w = floor(log log Y / log log log Y),
    M = product of primes ℓ≤w,
    Z = exp(exp(3w)).

Test prime ports q≡3 mod 4 with Z<q≤Y and p>q. Set N=(p+q)/4 and F=gcd(N,M); this F requires only congruences, not a factorization of N. Let S_F be the ratios of divisors of F modulo q. Test

    p ∈ −S_F  or  p ∈ −4F S_F    (mod q).

Both give explicit denominators by the same construction as before: use the known ratio −p in the first test, and use (N/F)/s≡−1 when p≡−4Fs in the second. This derivation works regardless of the quadratic signs of the factors of F. The construction factors no input and does not need to guess an unseen factor.

## Exact logarithm of the CRT residual

For a fixed input phase a modulo 4M with gcd(a,4M)=1 and a≡1 mod 4, and at any q in the bank, F=gcd((a+q)/4,M) is well defined from q modulo 4M. For large Y, Z>4M³, since log M≤2w. Therefore for each q the two lists have exactly c(q,a)=2·3^ω(F) distinct residues, as rational injectivity and the exponent at 2 distinguish the lists. None is zero. Let beta_a(Y) be the relative density in phase a missed by the modular certificate (not necessarily by the row). CRT gives the product ∏_(q)(1−c(q,a)/(q−1)) for fixed Y, using the prime number theorem in fixed progressions. The quadratic and denominator error in its logarithm is O(9^w/Z)=o(1), uniformly in a.

Among prime port classes q≡3 mod 4 modulo 4M, factor 2 occurs in F with probability 1/2: precisely q≡−a mod 8. For odd ℓ≤w, F contains ℓ exactly at the one reduced phase q≡−a mod ℓ, with probability 1/(ℓ−1). CRT makes these class counts independent and independent of the choice of a. The average of c(q,a) over *all* reduced classes modulo 4M, weighted by zero for q≡1 mod 4, is therefore

    K(w) = 2 · product_(3≤ℓ≤w, ℓ prime) (1+2/(ℓ−1))
         = (2/3) · product_(ℓ≤w, ℓ prime) (1−1/ℓ²)/(1−1/ℓ)²
         ~ K₀ (log w)²,   K₀ = 2e^(2γ)/(3 ζ(2)).

Use [the Siegel–Walfisz prime number theorem in progressions](https://www.ms.uky.edu/~xsh228/MA761_FA18/riemann-zeta.pdf#page=34) in t≥Z: 4M≤log t for large w. Partial summation gives the harmonic prime mass on each reduced class over (Z,Y] as (log log Y−log log Z)/φ(4M) with absolute error O(exp(−c√log Z)), decreasing c if necessary. Multiplying by the number of classes and the largest weight 2·3^w still leaves o(1). Uniformly in a,

    log beta_a(Y) = −K(w)(log log Y−3w) + o(1)
                  = −(K₀+o(1)) (log log log Y)² log log Y.

Average over a to obtain the same asymptotic for the logarithm of relative missed density among p≡1 mod 4, or p≡1 mod 840 once w≥7. The certificate's missed density thus decays faster than every fixed power of 1/log Y. These are iterated prime-density limits for the certificate.

## One joint input/port limit

Let Y=c log log X with fixed c>0. The combined CRT modulus 4M∏_(q in bank) q is exp(O(Y)), hence bounded by a fixed power of log X. Siegel–Walfisz on the input primes, summed over the reduced classes modulo this modulus, gives the same asymptotic missed fraction beta(Y) up to a relative o(1), since the aggregate error is exponentially smaller than beta(Y); p≤Y are negligible. Thus one may choose the bank using the input bound and still get a quantifiable constructive answer on almost all primes, without a two-limit qualification for this schedule. The estimate neither says these are actual row failures nor excludes a sparse exceptional sequence. Every pass, however, produces a specific identity by known divisor ratios.
