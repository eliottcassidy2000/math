# The endpoint singular-factor average on short progressions

[The local endpoint calculation](https://github.com/eliottcassidy2000/math/blob/1668c70f3598dea688778fe4996b16d5248ba230/research/gilbreath_endpoint_tent_exact_per_prime_singular_factor.md) averages one prime's multiplier over a complete residue cycle. Here the product admits a uniform average on a finite interval or arithmetic progression, without averaging all residues of the wheel reaching the span.

**Proposition.** Fix k and A. Let F be any admissible set of k distinct integer offsets, x_t=a+Lt with L≠0, and let 1≤t≤H. Assume every nonzero |x_t−f| is at most H^A. Write ν_p=|F mod p|, and set
```
R_p(x) = (1 − (ν_p+1−1_[x mod p in F])/p)
         / ((1−ν_p/p)(1−1/p)),
C_L = product over p|L of R_p(a).
```
For x_t∉F the normalized prime-tuple singular-series multiplier is the convergent product of the R_p(x_t). Omit t with x_t∈F. Then
```
(1/H) sum_(x_t not in F) S(F∪{x_t})/S(F)
  = C_L · (1 + O_(k,A)(1/(log H · log log H))).
```
If one pinned factor vanishes, all terms vanish. The statement is about arithmetic weights of patterns, not detected prime tuples.

## Proof

For p∤L the complete local mean over t mod p is one. In fact
```
R_p(x)−1 = (1_[x mod p in F]−ν_p/p) / ((p−ν_p)(1−1/p)).
```
Fix y=c log H with a small absolute c and form W as the product of p≤y not dividing L. The elementary bound for the Chebyshev theta function permits c such that W≤H^(1/4). The small-prime product A(t)≥0 is W-periodic with mean one by CRT. Therefore its H-window average is 1+O(W/H), and omitting any k collision positions costs O(kW/H) since every A(t)≤W.

For p>y, p∤L and H sufficiently large at fixed k, the product of the R_p differs from one by at most a constant times
```
k sum_(p>y) 1/p²  +  sum_(p>y with p|product_f(x_t−f)) 1/p.
```
Indeed |log R_p| is bounded termwise by this expression's summands. It is uniformly bounded for x_t∉F: the product of the nonzero differences has logarithm ≤kA log H, and has at most kA log H/log y distinct prime divisors >y. This makes exponentiating harmless, including when some small local factors vanish (those t have A(t)=0). The first term is O(k/(y log y)) by the elementary prime-count bound and partial summation.

It remains to average the positive divisor contribution against A(t). For any y<p≤√H not dividing L, fixing t mod W and the condition x_t mod p ∈ F permits precisely ν_p residue classes mod p. CRT then gives at most ν_p(H/(Wp)+1) eligible positions of each fixed W-class. Multiplying by that class's weight and summing, the normalized weighted total is at most ν_p/p + ν_p W/H. Summing with weight 1/p costs O(k/(y log y)+kW log H/H). Finally, p>√H contributes O(kA/√H) pointwise by the same divisor count, and the average of A(t) is bounded. These errors prove the proposition.

When the offset window stays polynomially bounded in its number of sampled positions, the average gives a controlled version of the complete-residue calculation. It also isolates exactly what a wheel progression pays: the pinned-prime multiplier C_L, not an unconditional mean of one. It does not analyze automatically the union of irregular tent branches, excluded intermediate primes, growing k, or the Gilbreath prefix anchored at 2.
