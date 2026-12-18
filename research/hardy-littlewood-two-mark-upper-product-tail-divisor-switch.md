# Divisor switching controls the top product tail of the twin carry pool

For actual twin starts n≤X, use two fixed marks n+1 and n+3. For primes ℓ|n+1 and r|n+3 retain the weight log ℓ log r, and put L=log X. If 2≤H≤X^(1/2), then
```
Σ_(n twin, ℓ r > X²/H) log ℓ log r
  ≪ (X/L²)(1+log H)².
```
In particular the top subpower tail ℓr>X²/X^o(1) can be discarded at negligible cost after division by L². Together with the [lower-product tail](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md), this trims *both* extreme ends of the positive test. It does not evaluate the power-sized middle. The theorem concerns first-prime-divisor weights; the last section explains why these suffice on the global scale.

## Turn a large modulus into two small marked cofactors

Put a=(n+1)/ℓ and b=(n+3)/r. Then ab≤2H for large X, and g=gcd(a,b) divides 2. Choose the unique progression class n₀ mod q=lcm(a,b)=ab/g for n+1≡0 mod a, n+3≡0 mod b. The four desired prime values are the linear forms
```
n₀+qt,  n₀+2+qt,  (n₀+1)/a+(q/a)t,  (n₀+3)/b+(q/b)t .
```
At primes not dividing 6ab their four forbidden roots are distinct: after multiplying by the units a or b as appropriate, the four offsets are 0,2,1,3. At primes dividing ab the upper sieve factor increases by at most (1−4/p)^(−1) for p≥5. The finitely many smaller primes cost only an absolute factor, or give no survivors. Thus the usual four-form upper sieve on an interval of length ≍X/q gives
```
≪ (X/(q L^4)) · G(a)G(b),    G(u)=∏_(p|u,p≥5)(1−4/p)^(−1).
```
Here log(X/q)≍L. Prime values below the sieving threshold cause no difficulty: ℓ,r≥(X²/H)/(X+3)≫X^(1/2), and n must also be ≫X^(1/2). Choose the sieving limit below X^(1/4). The argument is uniform in the two cofactors (the bad-prime factor was kept explicitly).

With each log weight ≤L+O(1) and q≥ab/2, sum over ab≤2H. Expanding G(u)=Σ_(d|u)g(d) with nonnegative squarefree coefficient g(p)=4/(p−4) gives Σ g(d)/d<∞ by the Euler product, so Σ_(u≤Z)G(u)/u≪1+log Z. Squaring this bound proves the claimed tail estimate. Only upper bounds are used.

## Repeats can be removed before either end is trimmed

For either fixed mark k=1,3, the contribution of repeated prime powers to the one-mark weight is O(X/L²) summed over twin starts. To see this, for p^j≤√X, j≥2, apply the two-form upper sieve in one progression and sum the convergent series Σ log(p)/p^j. For larger repeat powers p^j≤X+3, the literal count X/p^j+1 and the elementary power count O(U^(1/2)log U) on a dyadic band [U,2U] give a total O(X^(3/4)L³), even ignoring primality. Thus replacing either full valuation count by its first-power version changes the two-mark weight sum by O(X/L), since the other mark contributes at most L+O(1). After division by L² this is O(X/L³). This argument is global, not a statement for arbitrarily short windows.

In particular with any fixed 0<ε≤1/2, the two removed regions ℓr≤X^ε and ℓr>X^(2−ε) together cost O(ε² X/L²) after normalization when εL≥1, plus the negligible repeat-power error. At the upper end the marked complementary product ab is the more economical coordinate. At the lower end it is ℓr. This is the precise complementary-factor operation behind the digit-table analogy; it does not supply a twin main term on the surviving moduli.
