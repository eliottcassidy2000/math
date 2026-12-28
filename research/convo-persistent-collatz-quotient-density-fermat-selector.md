# Persistent signed table quotients: exact density spectrum and a Fermat selector

**Proved for starting-height densities, on both signed rails.** Source conversation exchange 21, lines 24,822–26,359 (fully read); the archived [signed table common quotient theorem](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_signed_collatz_table_common_quotients.md) already proves the finite marked gcd formula and conditional descent for retained quotients >3. The new result computes the actual density of all persistent overlaps, as a finite-horizon observer, and isolates an exact Fermat totient coefficient.

For sigma=±1 and positive odd u, take the accelerated signed map u'=(3u+sigma)/2^j, j=v2(3u+sigma). Table label m=4u+sigma. Start at u_0 with L accelerated steps j_1,...,j_L, and denote G_L=gcd(m_0,m_1,...,m_L). Recall the exact relation
    2^j m' = 3m + sigma(2^j+1).
Since every table label is odd, common divisibility propagates iff it divides 2^j+1 on each step. Hence G_L=gcd(m_0,2^j1+1,...,2^jL+1). If the j_i have different dyadic valuations the latter return gcd is 1; otherwise it is 2^g+1, g=gcd(j_i), by the ±1 order clock.

## 1. Exact natural densities

For a fixed finite exponent word, the source odd-height cylinder has relative natural density 2^(-sum j_i) among positive odd starts: invert each branch in Z_2 as (2^j u'−sigma)/3 with odd endpoint. Within this dyadic cylinder m_0 modulo any odd modulus is uniform by CRT. This holds also when the modulus is a composite made from the actual return word. It is a starting-height assertion, not stochastic independence along any one integer orbit. Countably many words may be summed for fixed L: the event some j_i>J is bounded by L 2^-J in natural density, by splitting on its first occurrence into finitely many bounded-prefix cylinders. Thus the finite-word density extends to the full finite-horizon observation by truncation.

For an integer e>=1 put
    f_e=sum_(t>=0) 2^(-(2t+1)e)=2^-e/(1−2^-2e).
This is the probability that one exact exponent is an odd multiple of e. For any odd D>1, if there is a least e(D)>0 with 2^e(D)≡−1 mod D, then ord_D(2)=2e(D) and the return exponents are precisely odd multiples of e(D). Otherwise no common divisor D occurs. Consequently
    dens{D | G_L} = D^-1 f_e(D)^L
in the first case, and zero in the second. For D=1 this density is one.

A second exact description retains the exponent gcd: the probability of all same dyadic valuation and gcd exactly g is
    w_g(L)=sum_(h odd>=1) mu(h) f_(gh)^L.
This is inclusion-exclusion of the odd multiples in the gcd of j/g. Conditional on this event G_L is distributed as gcd(m_0,2^g+1), so
    dens{G_L=d}= [d=1](1−sum_g w_g)
     + sum_(g:d | 2^g+1) w_g * phi((2^g+1)/d)/(2^g+1).
All component words and the starting-label ownership are retained in deriving this mixture.

## 2. The spectrum of nontrivial persistence

Define B_e=1−phi(2^e+1)/(2^e+1) and
    C_e=sum_(h|e, h odd) mu(h) B_(e/h).
Then the exact positive-odd-start density is
    P_L := dens{G_L>1}=sum_(e>=1) C_e f_e^L.
Proof: either use the preceding gcd mixture or inclusion-exclusion of the divisors D of 2^e+1. For a given e, such divisors with D>1 have e(D)|e with e/e(D) odd, and conversely. Thus the total signed prime-support mass B_e decomposes into C_e indexed by the exact minimal return exponent; invert over odd divisors. Absolute summability for L>=1 follows from |C_e|<=tau(e)<=e and f_e<= (4/3)2^-e. Interchanges are therefore justified, also in the direct gcd mixture by the bound sum_e f_e^L tau(e). The rates are strictly decreasing.

First coefficients and rates:
    e=1: C=1/3, f=2/3
    e=2: C=1/5, f=4/15
    e=3: C=0,   f=8/63
    e=4: C=1/17,f=16/255
    e=5: C=2/33,f=32/1023
    e=6: C=4/65,f=64/4095
The missing third coefficient is exactly the fact that 2³+1=9 introduces no new prime support beyond 3, rather than the absence of order-six return of the higher prime power 9. This is the same 2^6−1 primitive-divisor exceptional seam from the earlier 7,21,63 archive, now in a density observer (not equality of proof problems).

In particular
    P_L=(1/3)(2/3)^L + (1/5)(4/15)^L + (1/17)(16/255)^L + O((32/1023)^L).
The density of a nontrivial common divisor other than a power of 3 has leading term (1/5)(4/15)^L, with error O((16/255)^L): for primes q≠3,5 the least exponent is at least 4, and the contribution of each prime is at most q^-1 f_e^L; there are at most O(e) primes dividing 2^e+1 at any e. This distinguishes the dominant 3 retention from the genuinely stronger halving debt. The finite-prefix existence by CRT is compatible with exponential scarcity.

Since the rates are known and strictly decreasing, each coefficient C_e can in principle be recovered from the exact sequence P_L by successive leading-exponential subtraction and a limit. No claim of efficient finite-precision inversion.

## 3. Direct conditioned Fermat read

Fix e=2^r and condition on every one of L exponent marks being an odd multiple of e. The word has density f_e^L before any odd prime restrictions. On this bank the exponent gcd is e times an odd integer. With conditional probability tending to one it is exactly e: if not, some odd prime ell divides every j_i/e, which has conditional probability (f_(ell e)/f_e)^L. The union bound is at most
    sum_(ell odd prime>=3) (f_(ell e)/f_e)^L = O_e((f_(3e)/f_e)^L).
The bound follows by geometric decay; fixed e. Thus for each d|F_r=2^e+1 the conditional density tends to phi(F_r/d)/F_r, with error at most that bound, and the total nontrivial-overlap probability satisfies
    P(G_L>1 | all j_i odd multiples of 2^r)
      = 1−phi(F_r)/F_r + O_e((f_(3e)/f_e)^L).
The limiting value is exactly 1/F_r iff F_r is prime; if composite phi(F_r)<=F_r−2. The exact support of the limiting gcd also names each divisor. Equivalently C_(2^r)=B_(2^r), since there are no odd divisors greater than one. In this way the entire family of Fermat prime tests is built into the density spectrum of the signed table overlap, not merely the formal occurrence of a Fermat number as an endpoint gcd. This is an equivalence using exponentially rare word banks, not a faster primality test or a proof of compositeness across all r.

## 4. Physical limits and archive placement

The existing deterministic descent bound remains separate: a retained q>3 forces every j>=2, giving u'−1<=(3/4)(u−1), so only finitely many steps can retain it before reaching 1 or losing the mark. A positive + rail at 1 retains q=5 indefinitely; the minus rail's checkpoint 1 retains 3 with j=1. No positive infinite divergent trajectory can retain a fixed common divisor >3. This statement does not rule out loss then replacement of prime owners, and the density result cannot prevent a deterministic exceptional orbit choosing rare words.

- [Exact common table quotient](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_signed_collatz_table_common_quotients.md) supplies the finite-word geometry and CRT attainment.
- [Long two-rail joins](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-table-rail-coprime-gluing-ternary-long-joins.md) requires named terminal delay; our observer retains all named exact exponents and the starting odd modulus.
- [Fermat square-class lift](https://github.com/eliottcassidy2000/math/commit/b21ac137bd04695574f6c3253e88a603f8789e62) retains Gaussian ownership after a proper factor is named. Here a conditioned density coefficient can detect whether prime support is nontrivial but cannot construct a uniform proper factor.
- [Algebraic credit tail](https://github.com/eliottcassidy2000/math/commit/1c4454b3e7c721bc568cf6dfcaaf3c63d4ae39aa) uses finite dyadic cylinders for a first-hit debt. Both density statements keep the actual physical prefix and require a separate all-path upper bound.



### Paying the first lost mark (credit bridge)

A run of L retained steps for q>3 with least half-order e has credit sum at least (4e−7)L in the proposed 7/4 tariff. The first step on which q disappears has j>=1, costing at worst 3. Thus the whole run plus its first loss has net credit >=(4e−7)L−3. If e>=3, even one retained step pays the loss; for e=2 (the prime 5 case) three retained steps suffice. This bound is deterministic, independent of the height or cofactor, and on any collection of *disjoint* retained-run-plus-loss intervals their credits add without duplication. It does not provide a decomposition of every orbit into such intervals: the gaps and the e=1 rail (q=3) remain unpriced. In particular replacing one prime owner with another cannot be counted as free credit merely because both endpoint overlaps are large. This answers the local first-loss question without inserting a fictitious common factor after its loss.

The transcript's quartic 2-adic isometry, octal Jacobi labels, powers-of-four square-sum lifts, dyadic fruit obstruction and square-shell tensor sieve are distinct finite or conditional statements. In particular the square-root classification by prime Jacobi signs fails for composites, and no Legendre proof follows from the sieve rank or fourth-power smoothing. The unsolved step here is whether replacement of persistent prime owners can be controlled together with actual positive height. Neither Collatz nor Fermat completeness is established.