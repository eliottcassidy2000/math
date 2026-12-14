# Exact full Egyptian representation counts at selected rows

[Euler's row-prime amplifier](https://github.com/eliottcassidy2000/abstract-structures/commit/1103ca0f3bf0a57d2f8c28e3c685f4bfcee4d9fd) counts supplied template families. The same factor read has an exact law for the **full** number of representations. It also gives a conditional construction prescribing arbitrary nonnegative full row counts, including even numbers and zero, at a finite bank of newly selected prime residuals.

Throughout, a row means the prescribed smallest denominator X=(P+r)/4, with r≡3 mod 4 and P>r prime. Put N=PX. The exact factor criterion is
```
(rY−N)(rZ−N)=N²,      F=rY−N>0, G=rZ−N>0,
F≡G≡−N mod r.
```
Here N is a unit mod r and congruence for one factor implies it for the other. Every admissible positive pair gives Y,Z>X since P>r. The involution F↔G is free: a fixed factor N would require 2N=0 mod r. Therefore the total number of unordered rows is **half** the number of eligible divisors F of N². There are no missing branches of the factor equation.

## 1. An unconditional exact multiplier for the entire row count

If q is a prime 1 modulo r with v_q(X)=e and q≠P, put N₀=N/q^e. Index a divisor of N² by F=q^j F₀, 0≤j≤2e and F₀|N₀². Since q≡1 mod r, the congruence for F is the same as F₀≡−N₀ mod r, independently of j. Thus the **full** row count equals (2e+1) times the core divisor-pair count, not just a supplied lower bound. Multiple primes of class 1 give the product of these factors. On any finite residual bank the required fresh private prime valuations can be independently fixed by CRT, as in Euler’s construction. Dirichlet gives the input primes, so this prescribes independent **odd divisors of the full counts**. The remaining core may vary with P.

There is also an exact reduced-group variant. For fresh q_j whose classes are generators of independent cyclic factors of an odd-order subgroup H of (Z/r)⁎, choose 2e_j+1 to be an odd multiple of that cyclic order. The private exponent box then covers H uniformly. The remaining divisor test is precisely a coset test mod H, multiplied by the product of those quotients. In particular for prime r≡3 mod 4 use one q generating the square subgroup and set 2e+1=L·(r−1)/2 with L odd. Write N₀ for the core, and B₊ for the product of 2v_ℓ(N₀)+1 over the square-class prime factors ℓ of N₀. The full count is exactly
```
L · [tau(N₀²)−B₊]/4.
```
Indeed N₀ is a square modulo r (N≡P²/4, and q is square), whereas −1 is nonsquare. The signed divisor sum is B₊; a nonsquare prime’s exponents 0,…,2a have alternating sum one. This is a quotient calculation for the actual fiber, not an assumption of equidistribution of an unmarked divisor set.

## 2. Conditional exact arbitrary counts, not only odd multipliers

**Theorem.** Given a finite vector of nonnegative integers w_i, choose a corresponding finite bank of distinct large prime residuals r_i≡3 mod 4. Under Dickson there are infinitely many prime inputs P≡1 mod 840 for which the **complete** row at X_i=(P+r_i)/4 has exactly w_i unordered representations. The rows are finite and named; this theorem does not limit other rows or assert a chosen least residual.

The local mechanism is one private prime **λ≡−1 mod r of even valuation 2w**, not a prime of class 1. Choose a generic P residue modulo prime r>5 with
```
P not in {0, ±1, ±2, ±4} mod r.
```
Force the exact shape X=λ^(2w) T, with T a prime different from P and λ. For w=0 use just X=T. The private valuation is even, so T≡P/4 mod r. For a divisor F of N²,
```
F/N = P^x T^z λ^y = P^(x+z)·4^(−z)·(−1)^y   mod r,
x,z ∈ {−1,0,1},    −2w ≤ y ≤ 2w.
```
The normalized factor must be −1. If (x,z) is not (0,0), the first two factors cannot be ±1. Indeed if x+z=0 with z nonzero, one would need 4≡±1; the other possibilities require P≡±1, P≡±4, or P²≡±4. Since −1 is nonsquare, the last excludes only ±2. Consequently x=z=0, and exactly the 2w odd exponents y are allowed. Exchanging the factors pairs y with −y, giving precisely w unordered representations. When w=0 no such factor is present and the count is zero.

## 3. Simultaneous admissibility without extra unknown factors

Let K be one plus the number of rows. Pick the residual primes distinct and larger than K+10, all congruent to 3 mod 8 and to 1 modulo every odd prime ≤K and every odd prime dividing 840. This is one reduced progression, so Dirichlet gives arbitrarily large choices. At all those small odd testing primes impose P≡1, and impose P≡1 mod 8. In particular each X_i is odd. At each r_i choose P mod r_i outside {0,±1,±2,±4} and all classes −r_j. Fewer residues are excluded than r_i.

For w_i>0 choose distinct private primes λ_i≡−1 mod r_i, above every residual and all the small testing primes, and impose
```
P ≡ −r_i + 4 λ_i^(2w_i)    mod λ_i^(2w_i+1).
```
Let T_i=(P+r_i)/(4 λ_i^(2w_i)), taking λ-factor one when w_i=0. On the indicated CRT progression these are integral affine forms. At a private prime the own cofactor is 1 modulo that prime, all other cofactors are units, and P is a unit. At a residual prime all cofactors are units by phase choice. At the frozen small primes they are units by the common congruences. At every remaining prime the slopes of the K forms are units and at most K roots are excluded, fewer than that prime. The forms have distinct rational zeroes because the r_i are distinct. Dickson now supplies P and all cofactors T_i prime simultaneously. Taking sufficiently large P keeps T_i distinct from every fixed factor and from P. The local divisor proof applies to every row with no unobserved factors.

An unconditional single-input example is P=1205537, r=11, X=301387=43²·163. Here P≡3 mod 11 and 43≡−1. The unique row has remaining denominators 33798435332 and 1453332719276. Checking the prime factors and the six excluded phases already proves uniqueness; this is not a minimum-residual claim.

Method archive: [quadratic endpoint in the anchored character projection](https://github.com/eliottcassidy2000/math/commit/3a7932856ad19d087eb4ce7fe8f0d7d94e421c34), [finite-torus coordinate marks](https://github.com/eliottcassidy2000/math/commit/9bd4f01643674cff3635573897109f20deab440a), and [commutativity breaks along the division-algebra ladder](https://github.com/eliottcassidy2000/math/commit/036ad537edf1351514ab69dfddee8d9569ccbc8d) supplied three distinct prompts: separate a surviving nontrivial character from the uniform count; use subgroup generators rather than one giant CRT histogram; retain which inversion symmetry is genuinely fixed-free. The exact prescribed-weight infinitude is conditional; the factor counts and the odd-divisibility prescription are unconditional.

**Ensuring a nonzero full count unconditionally.** In the odd-divisor prescription of §1, one may also choose one fresh prime λ≡−1 mod r per row and require λ|X by CRT. Then the factor pair \((λN,N/λ)\) is admissible, so the full count is a **positive** multiple of every prescribed odd row factor. This requires no cofactor primality and works on any fixed finite bank of residuals r≡3 mod 4, not just a bank already certified by a companion template.
