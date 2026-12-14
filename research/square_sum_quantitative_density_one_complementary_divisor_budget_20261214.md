# An input-height rate from complementary divisors

The [marked first-moment analysis](https://github.com/eliottcassidy2000/math/blob/171a46f163b372e2b8ec2014ccea08ac9695ec57/research/linear_scale_polynomial_divisor_sparsity_and_sharp_clipped_budget_20261214.md) finds the stronger exponent 0.08607… in *mark depth*, not input height. For a quadratic we can get a smaller unconditional exponent in actual input height, without a growing marked congruence or a uniform Hooley theorem. The key is that the complementary divisor is also on the linear scale.

**Theorem.** Let F be a fixed irreducible integer quadratic with no fixed prime divisor. For fixed 0<α<β and X large,
```
 # {X<a≤2X : some d| |F(a)| lies in (αX,βX]}
   ≪_(F,α,β) X/(log X)^η,
 η = 1 − (e/2)log 2 = 0.0579153073…
```
Thus for every fixed positive center C with nonsquare 2C, the larger-endpoint deletion bank satisfies `#(A∩[1,M])=M−O_C(M/(log M)^η)`. In particular
```
 r²−C ≤ H_C(r) ≤ r²+O_C(r²/(log r)^η)
```
for the minimum maximum label of an induced subdivided r-star with prescribed center C. This is a rate for the actual graph. It is weaker than the full conjectural [Ford–Qian law](https://arxiv.org/pdf/1910.02832#page=3).

## Two weighted means

Write Ω_*(m) for the number of prime factors with multiplicity after ignoring primes below a sufficiently large **fixed** cutoff, also including the bad primes of F in those ignored. Then Ω_* is completely additive, even when the compared factors share a prime. Let ρ(d) count the roots of F modulo d.

For fixed u>1, the [Nair–Tenenbaum estimate, Corollary 3](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=7), gives
```
 Σ_(X<a≤2X) u^Ω_*(|F(a)|) ≪_(F,u) X(log X)^(u−1).
```
To see the hypotheses directly, take the ignored-prime cutoff so large that u≤p^ε at every counted prime, with ε as small as required in the theorem. The weight is completely multiplicative, bounded by n^ε and by u^Ω(n). The Euler-product bound for the sum against ρ(n)/n has exponent u, from Σρ(p)/p=log log X+O_F(1), and the sieve product subtracts one. Higher powers contribute a bounded factor.

For fixed v∈(0,1) and fixed 0<c_0<c_1, the same estimate with the *linear polynomial* Q(d)=d and multiplicative weight ρ(d)v^Ω_*(d) gives
```
 Σ_(c_0X<d≤c_1X) ρ(d) v^Ω_*(d) ≪_(F,v,c_0,c_1) X(log X)^(v−1).
```
Indeed prime-power root counts for fixed F are bounded, so this weight is O_(F,ε)(d^ε) and is bounded by A^Ω(d) for a fixed A. Its first-prime terms are vρ(p) outside the fixed ignored set. Cover the fixed factor interval by finitely many dyadic intervals if needed. Both Euler-product calculations use [Ford–Qian, (2.1) and Lemma 2.1](https://arxiv.org/pdf/1910.02832#page=4).

## Split the factor count between the two balanced sides

Let L=log log X and select 1<s<2. Inputs with Ω_*(|F(a)|)>sL are at most O(X(log X)^−I(s)), by the first weighted mean with u=s, where I(t)=t log t−t+1.

At a remaining hit, write |F(a)|=de with the named d. Since |F(a)|≍_F X², both d and e lie in a fixed proportional window about X. At least one of them, say b, has Ω_*(b)≤sL/2. A fixed such b can divide F(a) at no more than O(ρ(b)) arguments in (X,2X]. By the second weighted mean at v=s/2, the total from these arguments is O(X(log X)^−I(s/2)). Setting s=e/2 balances the two exponents: I(s)−I(s/2)=(s/2)(log(2s)−1)=0. Their common value is η.

For the port bank, take F(a)=a²−2C; it has no fixed prime divisor since its values at 0 and 1 differ by one. If a∈(X,2X] has a smaller partner b, then `z−b=(a²−2C)/(z+b)` is a divisor in a fixed proportional window about X. This deletes O_C(X/(log X)^η) roots on each large dyadic block. Sum geometrically, absorbing the portion below √M, to get the bank's count. The [quantitative port-to-leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) loses only a stretched-exponentially small fraction of the ports, negligible at this rate. Choose M=r+O_C(r/(log r)^η) and use max label ≤M²−C. The converse follows by counting the r distinct roots up to √(H_C(r)+C).

The exponent reflects two separate one-sided moments: it does not count joint placements of divisors within their windows. For higher-degree polynomials the complementary factor need not be on this same scale; this proof does not give the asserted rate there.
