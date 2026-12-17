# A polylogarithmic local-series error reaches the critical far-edge scale

The [shrinking-band reduction](https://github.com/eliottcassidy2000/math/blob/23286ed345cf8dfc56f0102089ca92dabcac8da0/research/hardy-littlewood-shrinking-far-edge-rectangle.md) and the [reciprocal-envelope refinement](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) leave a four-prime estimate on separations X−O(X/log X). The local calibration is considerably better than the [short CRT truncation bound](https://github.com/eliottcassidy2000/math/blob/f831cae885056819fd0c756df3a0e96f644e91b3/research/littlewood-hardy-littlewood-shrinking-far-band-singular-series.md): by expanding the local collision factors, the four-form singular series has **additive error O(log⁴ X) on every interval** of far shifts. To meet the critical relative target o(1/log X), keep the two separate reciprocal log-square weights rather than replacing both logarithms by log X.

## Local mean with a uniform additive error

Write s₂=2C₂. Let S(h) be the four-form singular series for {0,2,h,h+2}. For an interval J⊂[3,X], uniformly in its location and length,
```
Σ_(h∈J∩Z) S(h) = s₂² |J| + O(log⁴ X).
```
The rounding of |J| costs O(1). Admissibility at 2 and 3 forces h≡0 mod 6; the product of those local factors on this class is 27/2. At each prime p≥5 the generic factor c_p=(1−4/p)(1−1/p)^−4 is multiplied by
```
1 + [2·1_(h=0 mod p) + 1_(h=2 mod p) + 1_(h=−2 mod p)]/(p−4).
```
Expand the positive product. A term has a squarefree modulus d with primes ≥5, one of three specified classes at each such prime, and a coefficient equal to the product of the corresponding weights 2/(p−4),1/(p−4),1/(p−4). Together with h≡0 mod 6 it picks one class modulo 6d. For h in the stated range, every present d divides h(h−2)(h+2), so d≤(X+2)³. Count each term by |J|/(6d)+O(1). The total error is bounded by the sum of coefficients for d≤(X+2)³, at most
```
∏_(5≤p≤(X+2)³) (1+4/(p−4)) ≪ log⁴ X
```
by Mertens. The tails in the density stretch to infinite d at negligible cost: their total is O(X^(−3/2)) since ∏_(p≥5)(1+4/[sqrt(p)(p−4)]) converges. The infinite density product is exactly s₂²: for p≥5 use (1−4/p)(1+4/[p(p−4)])=(1−2/p)², and at 2 and 3 include the factor 1/6. No prime-tuple asymptotic is used.

## Apply the logarithmically correct model

Write t=log X, and let the early cutoff P and late width X−Q both be comparable to Y=X/t. Count twin starts p≤P and Q<q≤X. At separation h the smooth model weight is
```
W(h)=∫_(2≤u≤P, Q<u+h≤X) du/[log²u log²(u+h)].
```
For each fixed u, the integrand as a function of h is supported on (Q−u,X−u], positive there and decreasing. Its variation is at most 2/(log²u log²Q). Thus the total variation of W is O(P/t⁴), by integrating in u. Apply the uniform singular-series estimate and summation by parts:
```
Σ_h S(h)W(h) = V(P)[V(X)−V(Q)] + O(P),
V(x)=s₂∫₂ˣ du/log²u .
```
Its relative error is O(t⁴/Y), far below 1/t. The main integral factors by changing variables from (u,h) to (u,u+h). Replacing both log weights by t^−4 would instead introduce a relative O(log t/t) in this regime, too large for the announced reciprocal-envelope threshold.

## An explicit remaining sufficient estimate

In that band, the count on every admissible h outside an exceptional set could be assumed to differ from S(h)W(h) by O(Y/t^(5+c)), for any fixed c>0. Allow the exceptional set to have size O(Y/t^(2+c)). Even the coarse [global Selberg upper bound, Lemma 2.3](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) suffices on the discarded shifts: each is O(S(h)X/t⁴), and S(h)≪(log t)² by bounding p≤t with Mertens and large prime divisors by log(h(h−2)(h+2)). The resulting normalized lost mass is O((log t)²/t^(1+c))=o(1/t); the model mass lost is smaller. Inadmissible shifts contribute O(Y) from a forced occurrence of prime 2 or 3 and are negligible on the critical scale. Thus this precise moving forecast would supply the critical rectangle assertion and prove the twin main term by the aforementioned reduction. The forecast is still open.

The elementary divisor expansion is useful because it avoids paying for the enormous period of all local factors. It proves the expected scale and controls rounding of local constraints, not simultaneous primality.
