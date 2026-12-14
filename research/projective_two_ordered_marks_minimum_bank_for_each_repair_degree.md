# Every two-mark repair degree, and the exact minimum number of sites it costs

Use the [cyclic norm descent criterion](https://github.com/eliottcassidy2000/math/blob/e71c965758b75f923445d78b684d24a61f14aafa/research/ramanujan_two_mark_projective_descent_norm_and_exact_repair_fields.md). Let K=F_(s^e), q-power here meaning x↦x^s, and keep two ordered marks at 0 and ∞. Let r be the least extension multiplier in which a scale of a nonempty bank S⊂K* is fixed. Then:

1. The possible r are **exactly the divisors of the part of s−1 supported on primes dividing e**.
2. For any such r, define e_r=∏_(l|r) l^v_l(e) (the corresponding part of e). Every bank with minimum multiplier r has `r e_r` dividing its number of unmarked sites.
3. The bound is tight. The **minimum total bank size is 2+r e_r**.

In particular, for an odd quadratic extension, a multiplier 2^u first occurs at total size exactly 2+2^(u+1), agreeing with the explicit 0,∞-marked construction. The general result also separates mixed prime powers: one must pay the entire primary part of the original extension degree for each prime used in the repair. This is a finite chart statement and not arithmetic descent across primes.

## Size forces a primary period

Let N=s^e−1, h=|Stab(S)|, and use exponents relative to a generator of K*. The quotient by the stabilizer is cyclic of order m=N/h. The bank becomes a set B of residues modulo m that has no nontrivial translation stabilizer. A chosen stabilizing lift gives the affine map T(x)=sx+b on this quotient. Its norm in F_s* has order (s−1)/gcd(s−1,b), since the norm of a generator is a generator of F_s*.

Fix a prime l dividing r. Put a=v_l(s−1), t=v_l(h), u=v_l(r), D=v_l(e), and E=v_l((s^e−1)/(s−1)). If the l-part of the obstruction is nontrivial, the least-lift criterion in the linked proof says the l-part order of the chosen norm is exactly l^u: it exceeds the l-part order l^max(0,t−E) of the norm of the stabilizer, and all norms in the same coset have the same valuation there. Also t≥u because the norm of the lift belongs to the stabilizer. Consequently v_l(b)=a−u, with a−u≥0, and t−E<u. This is only possible if l divides e, by the usual valuation of the geometric sum (in particular E=0 when l does not divide e).

If a quotient site is fixed by T^j, then
```
    [(s^j−1)/(s−1)] · (b+(s−1)x) ≡ 0 mod m.
```
The second parenthesis has valuation exactly a−u for **every** x, so the geometric sum must have valuation at least E−t+u>0. For odd l dividing s−1 its valuation is v_l(j), and E=D. Therefore every cycle length is divisible by l^max(0,D−t+u). For l=2 the length must first be even. At even j the geometric-sum valuation is v₂(j)+v₂(s+1)−1, and E=D+v₂(s+1)−1 because e is even. This gives v₂(j)≥max(1,D−t+u). These geometric-sum valuations follow by the elementary lifting-the-exponent identity. The bank is a union of whole affine cycles. Its size is h times that quotient size, hence gains at least D+u powers of l in either case. Multiplying over primes dividing r proves the divisibility claim and rules out any extra repair prime power.

## One affine orbit attains all bounds at once

For any admissible r take h=r and L=e_r. With m=N/r, choose
```
    b = (s−1)/r · (s^e−1)/(s^L−1).
```
This is an integer because L divides e and r divides s−1. In Z/m take the orbit of zero for x↦sx+b. It consists, in cyclic order, of b(s^j−1)/(s−1) for j=0,…,L−1, and the next value is exactly m. Its successive circular gaps (including the wrap back to zero) are b,bs,…,bs^(L−1). They are distinct if L>1, so a nonzero translation could not fix the unique largest gap; the singleton case also has trivial stabilizer. Lifting all these sites to the original torus makes the stabilizer exactly the subgroup H of order r and the unmarked bank has exactly rL sites.

The chosen norm exponent b has cyclic order r in F_s*: the integer (s^e−1)/(s^L−1) is congruent to e/L modulo s−1 and is coprime to r. For each l dividing r, the norm of H has strictly smaller l-part, because l divides e and the geometric sum has positive l-valuation. Therefore the least multiplier is precisely r by the cyclic norm criterion. This also supplies the r=1 case (one unmarked point). In contrast to merely counting stable classes, the lower bound is a necessary arithmetic period of each quotient cycle, and the upper bound is a single explicit orbit with no accidentally larger stabilizer.
