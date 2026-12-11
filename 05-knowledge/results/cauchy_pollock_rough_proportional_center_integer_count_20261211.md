# Rough proportional centers give X/(log X)^(3/4) actual Pollock targets

2026-12-11 · cauchy

For any fixed positive integer ratios A:B:C, the integer two-pair ansatz with centers Am,Bm and singleton Cm represents at least

```
                         c_(A,B,C) X / (log X)^(3/4)
```

different targets in [X,2X], for all large X. This includes the fixed all-equal case, without a free singleton. The earlier [proportional-center obstruction](pollock_proportional_center_sieve_cauchy_20261210.md) gave an upper bound of order X/√log X and a lower bound of order X/(log X)^(3/2) in the all-equal case using prime centers. The count here is of genuine integer **values**, not local candidates or representations with multiplicity. It neither gives positive density in the fixed-ratio family nor proves [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). It does not improve the separate [positive-density result with a free singleton](pollock_small_prime_center_scale_sharp_cauchy_20261210.md).

## 1. Choose a dense enough rough bank

Write T(x)=(x³−x)/6 for x≥1, K₀=2A³+2B³+C³ and K₁=2A+2B+C. With m coprime to 6 the exact integer value is

```
  T(Am−u)+T(Am+u)+T(Bm−v)+T(Bm+v)+T(Cm)
   = m (k_m+Q),    Q=A u²+B v²,    k_m=(K₀m²−K₁)/6.
```

Here k_m is an integer because m²≡1 mod 6 and K₀≡K₁ mod 6. Choose m in [Y,2Y], y-rough (no divisor prime ≤y), with

```
                         log y=(log Y)^(1/4).
```

Take all distinct positive form values Q≤κY², where κ=min(A³,B³)/4. Thus u≤Am/2 and v≤Bm/2 in any representation selected with nonnegative u,v, giving genuine admissible indices. Let E_m be the resulting target set; it lies below a fixed constant times Y³. The fixed positive binary-form estimate of Landau–Ramanujan/Bernays, in the form quoted in [Blomer–Granville](https://dms.umontreal.ca/~andrew/PDF/quadraticforms.pdf), gives |E_m|≍Y²/√log Y. For an imprimitive form, divide the fixed common factor out first. The fundamental lemma of the sieve gives ≍Y/log y rough choices of m in this dyadic interval, using the integer sequence with residue remainder O(1), level Y^(1/4), and log y=o(log Y). Hence

```
                     I := sum_m |E_m| ≍ Y³/(log y·√log Y).
```

## 2. Two-square-type sieve for each collision

For distinct m=ga and n=gb, with g=gcd(m,n), gcd(a,b)=1, a common N is gabt for an integer t. The form values are the two linear expressions

```
       bt−k_m,    at−k_n,    Δ=a k_m−b k_n
          =(a−b)(K₀g²(a²+ab+b²)−K₁)/6 ≠ 0.
```

The nonzero assertion is uniform for sufficiently large Y. We may count t in a full interval of length H≍Y³/(gab), which is ≫Y because gab=lcm(m,n)≤4Y². This extension of the interval never understates an upper bound.

For each prime ℓ with (−AB/ℓ)=−1, ignoring the fixed primes dividing 6ABK₀ and primes dividing ab, neither form value may have valuation exactly one: a nontrivial zero of Au²+Bv² mod ℓ is impossible. If ℓ∤Δ, the two excluded sets, each of size ℓ−1 modulo ℓ², are disjoint. At ℓ|Δ omit the test altogether and pay the inflation
```
                 W(Δ)= ∏_(ℓ|Δ, prime ℓ≥7) (1−2(ℓ−1)/ℓ²)^(-1).
```
We have enlarged the product to all indicated primes. The product over the good inert primes through z=Y^(1/100) is O(W(Δ)/log Y): inert primes have reciprocal sum (1/2)log log z+O(1), and primes dividing ab contribute O(1) to the omitted reciprocal sum since every such prime exceeds y. A nontrivial fixed quadratic character gives that inert-prime Mertens estimate; in particular no uniform discriminant estimate is being used.

For clarity, apply the upper fundamental lemma with squarefree sieve-index level Y^(1/4) and local test modulus ℓ². For index d, CRT gives at most 2^ω(d)d forbidden joint classes modulo d² and the interval remainder has that same bound. The total supported remainder is O(Y^(1/2)log Y) and is absorbed since H≫Y. The local density is at most 2/ℓ, so the sieve dimension bound 2 is uniform, and the level-to-sieving-parameter ratio is 25. See [Friedlander–Iwaniec, Opera de Cribro](https://books.google.com/books?id=GJSKAwAAQBAJ), fundamental lemma, and the signed weights in [the beta-sieve norm-form paper](https://www.cambridge.org/core/journals/journal-of-the-institute-of-mathematics-of-jussieu/article/polynomials-represented-by-norm-forms-via-the-beta-sieve/967CC74D681A1832C0AA219B4DF1A6CB). Thus

```
                         |E_m ∩ E_n| ≪ Y³ W(Δ)/(gab log Y).
```

## 3. Average rather than maximize the inflation

Fix rough g and rough a. Put U=Y/g. In the off-diagonal sum the two quotients a,b are comparable and each is at least y, since a=1 or b=1 would force both to be 1 or would violate m/n∈[1/2,2]. In particular U≥y/2. We claim

```
     sum_{b in [U,2U], y-rough, b≠a} W(Δ) ≪ U/log y,
```
where the bound may include b not coprime to a. For ℓ>(log Y)^2, all factors in W are bounded by exp(O(log Y/(log Y)^2)) since |Δ|≪Y³. For the smaller primes expand W as a squarefree divisor sum, with nonnegative weight at most C^ω(d)/d for an absolute C. Discard the expansion terms d>y^(1/8) at a uniform additive cost o(1) in W: with Z=(log Y)^2, Rankin at exponent 1/log Z bounds this tail by
```
           exp(−log y/(8 log Z)) ∏_(ℓ≤Z) (1+Cℓ^(1/log Z)/ℓ)
           = o(1).
```
The determinant, as a cubic in b, has nonzero leading coefficient modulo each expansion prime: g is y-rough and the fixed primes dividing 6K₀ can be ignored at bounded cost. Therefore d imposes at most 3^ω(d) classes modulo d. A class divisible by a prime of d contains no rough b. In each other class an upper fundamental lemma through y^(1/100), with level y^(1/8), gives uniformly
```
    ≪ (U/(d log y)) ∏_(ℓ|d)(1−1/ℓ)^(-1)
```
rough b. The progression is long enough since U/d≥y^(7/8)/2; the moduli coprime to d have remainder O(1). Summing over d is harmless, because the resulting Euler factors are 1+O(1/ℓ²). The o(1) discarded tail contributes o(U/log y) by the same rough sieve without an extra progression. This proves the claimed bounded mean.

## 4. Sum over the common divisor

The upper fundamental lemma gives O(U/log y) rough a as well, and a,b≍U. Thus for each g meeting the off-diagonal range, the sum of W(Δ)/(ab) is O(1/(log y)²). A partial summation using the same rough upper bound for horizons ≥y gives

```
       sum_{g≤2Y, y-rough} 1/g ≪ 1+log Y/log y ≪ log Y/log y.
```

One may get the requisite uniform upper bound for the rough count up to each horizon T≥y by sieving only through y^(1/100) with level y^(1/8); below y the only term in the reciprocal sum is 1. Consequently all ordered off-diagonal intersections satisfy

```
     sum_{m≠n}|E_m ∩ E_n| ≪ Y³/(log y)³ ≍ I
```
at the chosen y. Cauchy–Schwarz now gives |∪_m E_m|≳I≍Y³/(log Y)^(3/4). For the stated dyadic count take Y=(7X/K₀)^(1/3), restrict m to [Y,1.05Y], and also choose κ≤K₀/100. The same first-moment bound applies on this fixed shorter interval. The baseline is between (7/6+o(1))X and (1.05³·7/6+o(1))X, and the offset is at most 1.05·7X/100. Thus all constructed targets lie in [X,2X]; the collision upper bounds need not change.

The balance is meaningful: prime centers lose a full log in the first moment, while unrestricted centers pay too much in shared-divisor energy for this estimate. Here the average inflation costs no extra log log. With log y/(log Y)^(1/4)→∞ and still log y=o(log Y), the same bounds show that the off-diagonal count is o(I), so all but o(I) incidences have distinct values among the chosen centers. No upper bound of exponent 3/4 is asserted.

## Transfers and next barrier

- [March concentric-ring codec](https://github.com/eliottcassidy2000/math/commit/ed00120838bb879a242405844129b98af4792bb1): keep a scale ring and compare which parts actually overlap, rather than multiplying possible shell counts.
- [June Lonely Runner commensurability/resonance](https://github.com/eliottcassidy2000/math/commit/841ab1d94942388ab796808fec49f1faa54e02df): put resonant pairs in a separate relation class; here g=gcd(m,n) is the exact collision cost.
- [July connected multiplicative-box cascade](https://github.com/eliottcassidy2000/math/commit/b41a1fce4a08bfeb6e3393f5f150d6a3b9436dfe): separate a single-bank incidence count from genuine cross-bank collisions, and average divided content before applying Cauchy–Schwarz.
- Ramanujan's degree/marks tradeoff prompted spending only a subpolynomial center restriction and replacing the rest of the price by joint collision tests. The new shell-edge spectrum is not used as a substitute for integer coverage.

Next: a saving beyond this balanced gcd average would narrow the remaining log gap to the fixed-ratio upper bound. Universal Pollock coverage still requires changing the ratio pattern or leaving the two-pair ansatz.
