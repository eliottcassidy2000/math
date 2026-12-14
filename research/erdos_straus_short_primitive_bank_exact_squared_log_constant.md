# Exact squared-log constant for a collision-free Type II subbank

Fix m≥4, a cofactor 1≤s<m with gcd(s,m)=1, and a unit input phase b modulo s. At a row Y=(sq+1)/m with q a sufficiently large prime, retain just the reduced ordered pairs
```
(a,c)=1,   ac|Y,   ac≤q^α,   a/c≡−b (mod s),   0<α<1/2.
```
The phase condition is a/c≡−b because the physical hit is p≡−a/c mod sq. These pairs give **distinct** residues modulo q: a,c≤q^α, and two different reduced fractions have nonzero cross-product difference of absolute value less than q. They therefore specify a genuine subbank of the [cofactor-conditioned CRT bank](https://github.com/eliottcassidy2000/each-problem/blob/fda18c78d3fec76ea09bb97f8151da87388fd40e/erdos-242/type-ii-composite-cofactor-conditioned-miss-law.md).

Let C_α(q;b) be their count. The exact leading miss exponent through row K is
```
−log Π_(Y≤K) [1−C_α(q;b)/(q−1)]
   ~ [α² D(m,s)/(4 φ(m)φ(s))] log² K,
D(m,s)= Π_(p|s)(1−1/p)² · Π_(p|m)(1−1/p²) · Π_(p∤ms)(1+1/p²).
```
The coefficient is **the same for every unit b**, even though the finite row hit sets and full-bank counts depend on b. One may take the endpoint α=1/2 by budgeting ac≤√q/(log q)^A for a large fixed A. This is an exact coefficient for a truncated collision-free bank, not an asymptotic for the full divisor bank or the unrestricted first-hit law.

## Divisor weights in each cofactor phase

For R→∞, put
```
S(R;b)= Σ_(ac≤R, (a,c)=1, (ac,s)=1, a/c≡−b mod s) 1/φ(mac).
```
Character orthogonality gives
```
S(R;b) = [D(m,s)/(2φ(m)φ(s))] log² R + O_ms(log(2R)).
```
Here are the factors. After extracting 1/φ(m), a prime power p^e in ac contributes 1/p^e times v_p, where v_p=1 if p|m and v_p=p/(p−1) otherwise. The split into a or c supplies χ(p)^e+conjugate(χ(p))^e. The Dirichlet series for the coefficients *before* the harmonic factor 1/(ac) is therefore L(w,χ)L(w,conjugate χ) times an Euler factor H_χ(w), absolutely convergent in Re w>1/2: the local correction is O(p^(-1-Re w)+p^(-2 Re w)). For the principal character, the ζ(w)² factor gives the harmonic main term (1/2)log² R. Its analytic factor at one is precisely D(m,s): at p∤ms one gets (1−1/p)²(1+2p/(p−1)²)=1+1/p²; at p|m one gets 1−1/p²; at p|s the weight omits p and gives (1−1/p)². Absolute convergence at a point below one controls the truncation and the O(log R) term by convolution with the ordinary harmonic divisor sum.

For nonprincipal χ, the harmonic convolution of χ and its conjugate stays bounded. Split the hyperbola at √R, and use Σ_(n≤T)χ(n)/n=L(1,χ)+O_s(1/T) from bounded character partial sums. Each short outer harmonic sum is bounded, with summable inner errors; subtract the overlap. Convolving with the absolutely summable harmonic weights of H_χ preserves this O_ms(1) bound. Thus no nonprincipal phase contributes to the leading coefficient.

## Average on a prime shell, then sum the shells

On Z<q≤2Z freeze R=Z^α first, and impose that each chosen d=ac divides Y. This is the reduced progression sq≡−1 mod md, since (d,s)=1. By [Bombieri's large-sieve prime progression theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346), uniformly at the upper endpoint t∈[Z,2Z],
```
Σ_(Z<q≤t) C_R(q;b)
 = (Li(t)−Li(Z)) S(R;b) + O_ms(Z/log^C Z)
```
for any fixed C. To justify the weight, the multiplicity of a d is ≤2^ω(d). The unweighted absolute error sum has arbitrarily many inverse logarithms by the theorem. The error sum weighted by 4^ω(d) is O_ms(Z log^O(1) Z) by Brun–Titchmarsh and the Euler product bound for Σ4^ω(d)/φ(d). Cauchy–Schwarz then gives the displayed weighted estimate. The same proof covers R=√Z/(log Z)^A by choosing A sufficiently large for a fixed error exponent C>1 after weighting.

By partial summation, the prime-weighted shell total Σ C_R(q;b)/(q−1) has main term S(R;b)log(2)/log Z, hence is asymptotic to [α² D(m,s)/(2φ(m)φ(s))] log Z log 2. Squeezing between the budgets at Z and at 2Z allows q-dependent thresholds without changing that main term. Summing dyadic shells, log Z log 2 integrates to (1/2)log² K. Partial terminal shells are O(log K) by the same estimates, and replacing a q cutoff by K rows rescales it by the fixed factor m/s. Finally Σ C_α(q;b)²/(q−1)² converges, since C_α≤τ(Y²)≪_ε q^ε, so the quadratic logarithm corrections are bounded. This proves the coefficient. At the endpoint α²=1/4. For m=4 the endpoint coefficients are 9/(32π²) for s=1 and 9/(160π²) for s=3; the latter contributes exactly one fifth of the former at leading order in these truncated lanes.

The [relative prime transfer](https://github.com/eliottcassidy2000/math/blob/67468e2183ef1289e8f4fec9f8686cc09bb695f1/research/erdos_straus_composite_bank_actual_prime_near_log_windows_erdos_20261214.md) applies without change to these smaller coordinate hit sets for K=o(log X): they are still independent after conditioning on the common cofactor phase, and the bound needed for exceptional-character cancellation only gets smaller. This gives the same limit for the negative log of actual-prime miss fractions in that range.

## Structural comparisons

- [Terminal residue collisions and the divisor involution](https://github.com/eliottcassidy2000/abstract-structures/blob/6cf20c1c84258089762fd1ba5b4dcd9de11749a0/abstract-concepts/type-ii-divisor-involution-terminal-residue-collisions.md) distinguish the full divisor address from its physical residue. The short-product budget makes that projection injective.
- [Exact valuation fibers and a sharp Euler overlap price](https://github.com/eliottcassidy2000/abstract-structures/blob/e546dc3de779cca8eeff19d2733afa06876309f1/abstract-concepts/exact-valuation-fibers-sharp-prime-packet-price.md) motivates extracting exact local weights before multiplying phases.
- [The signed Rédei read](https://github.com/eliottcassidy2000/math/blob/e4c2396cd1810f83b4c12fcf9b363ae7797a4494/01-canon/theorems/THM-1966-signed-redei-count-independent-invariant-n7.md) is an analogous distinction between signed marks and a coarse total. Here the nontrivial marks persist finitely but disappear from the leading term.
