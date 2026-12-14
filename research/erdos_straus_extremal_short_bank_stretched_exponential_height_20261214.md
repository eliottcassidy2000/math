# Stretched-exponential height for saturation of the short Type II bank

For fixed m≥4 and all large K, attaining K+floor(K/m) ordered Type II witnesses at prime p>K requires **p≥exp(c_m K^(1/32))**. Below that height, the count is at least c'_m K/log K short of saturation. This strengthens the [two-residue height bound](https://github.com/eliottcassidy2000/math/blob/2dda9f63049840fc1ea4c73cf63fe77eb4edf7a4/research/erdos_straus_extremal_short_bank_requires_large_prime_20261214.md); it is not a first-witness bound.

Put X=K/m and B=X^(1/32). Use prime indices ℓ in (X/2,X], so each doubled row Y=mℓ forces D_ℓ=m²ℓ−1 to divide either p+m or mp+1 by the ordinary chart. Hence the lcm of those doubled moduli divides (p+m)(mp+1). It suffices to give this lcm logarithmic weight ≫B when at least half the marked rows double.

Sum the log of the B-smooth part over *all* marked moduli, counting powers: for each prime q≤B and level a≥1 the contribution is log q times the number of ℓ in the row with q^a dividing D_ℓ. Primes dividing m never contribute. For q^a≤√X the residue for ℓ is reduced. [Montgomery–Vaughan Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) bounds this count by 4X/(φ(q^a)log X), even counting all ℓ≤X. Summing 1/φ(q^a) over all a gives q/(q−1)^2. By the Mertens prime sum, the small-level weight is at most (4X/log X)(log B+O(1))=(1/8+o(1))X. For q^a>√X count integers instead, at most √X+1 per level and at most log(m²X)/log q levels per q. This contributes O_m(B√X log X)=o(X). Thus the total small-prime weight is at most (1/8+o(1))X.

The marked window has (1/2+o(1))X/log X prime indices. If at least half double, their log-modulus weight is at least (1/4+o(1))X. Subtract the small-prime weight: ≫X remains on q>B. Any such q divides at most X/q+1≤2X/B of the moduli. If ν_q is its largest exponent on the doubled rows, the contribution of q to their summed weight is at most (2X/B)ν_q log q. Summing shows their log lcm is ≫B. Taking logs of (p+m)(mp+1) proves the height bound. If fewer than half the prime-index rows double, each missed row loses one from its individual cap and other rows cannot make up the deficit.

The argument keeps the same two residue channels but prices large factors by summed logarithmic weight, including repeated factors. It needs no theorem on the largest prime factor of individual shifted primes.

## Tracking the first powers improves the exponent

For a fixed 0<b<1/2 put B=X^b. For each q≤B use the interval form of Brun–Titchmarsh on (X/2,X] itself for first powers. The corresponding small-prime weight is at most
`X Σ_{q≤B} (log q)/[(q−1)log(X/(2q))] = (−log(1−b)+o(1))X`.
The equality follows by partial summation of Σ_{q≤t} log q/(q−1)=log t+O(1); the positive reciprocal logarithm is of order 1/log X and its total variation is also O(1/log X). Powers a≥2 with q^a≤√X cost only O(X/log X), since Σ_q log q Σ_{a≥2} 1/φ(q^a) converges. Larger powers cost O_m(B√X log X)=o(X), as before. The rest of the lcm argument is unchanged.

Thus for any fixed doubled fraction f∈(0,1], every b<1−exp(−f/2) works for p≥exp(c_{m,b,f}K^b) when at least f of the final-half prime-index rows double. In particular the exponent can be any number below **1−exp(−1/2)=0.393469…** for exact saturation, or below **1−exp(−1/4)=0.221199…** with the same order K/log K deficit dichotomy.

## Averaging the marked first powers raises the exponent to one half

Use the [Bombieri–Vinogradov theorem, recalled in Baier–Zhao](https://www.impan.pl/shop/en/publication/transaction/download/product/82297#page=1) on ℓ in (X/2,X]. For fixed b<1/2 and B=X^b, the summed error in the first-power count, weighted by log q, is O_A(X/log^A X) for any fixed A: first take the max progression error per modulus, then absorb the factor log X by increasing the theorem's saving. The asymptotic main term is
`(li(X)−li(X/2)) Σ_{q≤B,q∤m} log q/(q−1) = (b/2+o(1))X`.
The earlier estimates for powers a≥2 still cost o(X). Thus any fixed f>b suffices for log p≫K^b whenever an f fraction of marked rows double. In particular **for each fixed b<1/2, below exp(c_{m,b}K^b) the deficit is ≫_{m,b} K/log K**: choose a fixed f strictly between b and 1, and apply the two alternatives.

One can also use the theorem's logarithmic margin at one half: choose a fixed B_0 large enough for the stated error and put B=√X/(log X)^B_0. Then the same estimates apply, the first-power price is (1/4+o(1))X, and the large exponent levels cost O(X log^(1−B_0) X)=o(X). Take f=3/4. It follows that below **exp(c_m √K/(log K)^B_0)** there is still a deficit of order K/log K. This is an averaged progression argument in the *prime indices of the short rows*, not a distribution assertion about the ambient prime p.
