# Divisor gaps and large prime-power blocks force a five-site edge gap

Write q=2h+1 and Δ=4h/3−s for a shortest nonreflected five-site tie. Let D(q) be the smallest divisor of q at least √q. The existing [largest-prime obstruction](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md) extends to two uniform bounds, with absolute implied constants:

    Δ+O(1) ≳ D(q)/√q,
    Δ+O(1) ≳ q^(-1/4) √P   for every prime power P dividing q.

The first specializes to the largest-prime bound when q has a prime divisor p>√q, since D(q)=p then. The second detects a large block of a **small** prime. In particular for every odd prime power q=p^r the gap is Ω(q^(1/4)) up to an absolute additive constant, including fixed p with r growing. It complements the [fixed-exponent multiscale bounds](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md), which can be stronger in some exponent ranges. This does not solve arbitrary smooth bases with balanced divisor spectra and no dominant prime-power block.

## The odd-slot divisor ceiling

It is enough to reason along a hypothetical sequence violating either claimed bound. Put M=1+|Δ|, equivalent up to a bounded shift by the uniform capacity upper bound on s. Both right-hand expressions are O(√q); the hypothetical sequence thus has M=o(√q). By [the profile theorem and quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md) orient the central-2 profile as (a,−b,2,−d,e) with

    R=q−2d, T=6b−q, H=3T−R in {14,16,…,28}, W=H−8R−36,
    18(a+e)=12q+W.

Here R,T,W are nonzero integers of size O(M). The endpoint branches already have a [pointwise square-root gap](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md), stronger than either claim.

The central trace yields q|abde and a normalized trace polynomial of size O(M²/q) at each odd slot u=2a/q, v=2e/q: use f_H(u), respectively 3 f_H(4/3−v), where f_H(X)=3HX²−(4H+24)X+36. This is the [fixed-cofactor denominator estimate](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) with the actual denominator left variable. If G=gcd(q,a), then u=2j/(q/G). Its quadratic value is either zero or has absolute value at least (G/q)². The zero case never occurs: for H<28 the roots are irrational; for H=28 the roots of the two polynomials are {1/3,9/7} and {1,1/21}, all with odd numerator and denominator in lowest terms, whereas 2j/(q/G) has even numerator in lowest terms. Thus

    gcd(q,a), gcd(q,e) ≲ M√q.

Also gcd(q,b)≤|T| and gcd(q,d)≤|R|, hence each is O(M).

## Route the divisors through the marked slots

Let G_a,G_b,G_d,G_e be the four gcds with q. Since q|abde, their product is at least q. If D(q)≤C M√q, the first bound holds already. Otherwise choose C larger than the constants in the odd-slot ceiling. Then neither G_a nor G_e is at least √q; by divisor symmetry each is at most q/D(q). Consequently

    q ≤ G_a G_b G_d G_e ≲ M² (q/D(q))²,

which forces D(q)≲M√q, a contradiction to failure of the bound. This uses the **divisor-free interval** around √q and is not just a test for a single large prime.

For the second bound fix P=p^r|q. From q|abde, one of a,e retains at least r−min(r,v_p(RTW)) powers of p. In fact, after charging v_p(bd), the smaller of the two odd valuations is at most v_p(a+e); truncating at r, these charges are bounded by the valuations of RT and W, respectively. This follows directly from the formulas for R,T and W, since p^r divides q, and remains valid at p=3.

Now the two smaller of v_p(R), v_p(T), v_p(W) cost only a bounded factor. Indeed

    gcd(R,T) | H,
    gcd(R,W) | H−36,
    gcd(T,W) | 9H−36.

All three constants are nonzero and uniformly bounded. Thus p^min(r,v_p(RTW))≲M. Some odd slot has gcd with q at least P/(CM); its upper ceiling then implies P≲M²√q, proving the claimed prime-power obstruction.

These bounds concern a formal Pascal carry tie. They do not constrain prime gap distributions or assert that any of the limiting profiles is attained.

## Odd products of comparable primes

For example let q be the product of 2m+1 distinct primes each between X and KX, with fixed m≥1 and K. For X large the products of at most m factors are below √q and those of at least m+1 are above. Thus the divisor-gap bound gives Δ+O(1) ≳_(m,K) q^(1/(4m+2)). In the three-factor case this is a pointwise **q^(1/6)** bound even though no prime or prime power exceeds √q. No assertion about all smooth bases follows.

The uniform single-prime-power estimate was found independently by [Shannon](https://github.com/eliottcassidy2000/math/blob/13f1fc926239c67fdd8991c1fd60a0a886a2f53c/research/shannon-pascal-five-site-largest-prime-power-gap.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/32e5ccfa95a6a12dfdcb880fb942a25e67e25611/research/hardy-pascal-five-site-prime-power-gap-varying-cofactor.md). The divisor-free square-root interval is the separate obstruction here.

## Unitary obstruction when no prime fits in a marked offset

Let p_min(q) be the smallest prime divisor, and U(q) the smallest **unitary** divisor of q at least √q. A unitary divisor uses each prime power of q either in full or not at all. There is an additional uniform bound

    Δ+O(1) ≳ min(p_min(q), U(q)/√q).

Indeed under a hypothetical violation, all prime divisors of q eventually exceed |R|, |T|, |W|. Thus they do not divide b,d,a+e. Because q|abde, each full prime power is forced onto one of a,e, and cannot be split between them (else its prime would divide a+e). The two resulting unitary factors multiply to q. Their maximum is at least U(q), but by the normalized quadratic it is O(M√q). This contradicts failure of the second bound within M=o(p_min(q)).

For q=(p₁p₂p₃)² with three distinct primes comparable to X, the ordinary divisor gap is trivial (q is square) and no individual prime-power block exceeds √q. Yet U(q) has order X⁴, while √q has order X³ and p_min(q) has order X. Thus the new test gives **Δ+O(1) ≳ q^(1/6)** on that family. More generally for an odd number 2m+1 of comparable distinct primes all raised to the same fixed exponent r≥2, the bound is Ω(q^(1/(r(2m+1)))) up to an absolute additive constant, with the multiplicative constant allowed to depend on comparability and the number of factors. This is a square-root divisor obstruction to the formal tie, not a hardness or primality claim.
