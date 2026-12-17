# A folded-normal law for prime precision on the Mondrian square ladder

The [exact stagewise formula](https://github.com/eliottcassidy2000/math/commit/86b885fc951db3f3d24b1081f48cb1ec3781d1e9) and [first two digit moments](https://github.com/eliottcassidy2000/math/commit/63dca7550d69dc6fb952726a6839b0e50a8f5c84) give a distributional refinement. Fix a prime p>24. Choose the number n of tiles uniformly from p^J,…,p^(J+1)−1, and write e_J for the p-adic valuation of that drawing's least normalized integer side. Then
[
\frac{e_J-J/2}{\sqrt J}\ →\ \tfrac12|Z|,
\qquad Z\sim N\!\left(0,\frac{p+1}{p-1}\right)
]
in distribution. In particular
[
\mathbb E e_J=\frac J2+\sqrt{\frac{p+1}{2\pi(p-1)}}\,\sqrt J+o(\sqrt J).
]
This averages over piece counts on the fixed construction, not over arbitrary perfect tilings.

## The two-state transfer

Put m=n for odd n and m=n−1 for even n. Up to at most two endpoint weights, m is uniform on the odd integers in the block (pair n=m,m+1). The J signs equal +1 or −1 according as floor(m/p^j) is odd or even, for j=J,…,1. Compare with an unconditioned uniform m in the same block. Its leading digit is uniform on 1,…,p−1, so the initial sign is fair. Each successive digit has an odd/even difference of one out of p possible digits. Since p is odd, the signs form a stationary two-state chain: they stay unchanged with probability a=(1+1/p)/2 and flip otherwise. Conditioning m to be odd multiplies the probability of each prefix sign word by a fixed strictly positive weight depending only on its final sign: the last digit has to realize one specified parity, and is independent of the earlier digits. The endpoint weights from the map n↦m change the resulting law by O(p^(−J)) in total variation.

If S is the sum of the J signs, the moment generating transfer, in sign order +,−, is
```
P_t = [[a·exp(t), (1−a)·exp(−t)],
       [(1−a)·exp(t), a·exp(−t)]].
```
The initial row includes exp(t) or exp(−t) for the first sign, and the terminal vector encodes the odd-conditioning weight. The top eigenvalue is
`lambda(t) = a cosh(t) + sqrt(a² cosh²(t)−1/p)`.
Its logarithm equals (p+1)t²/[2(p−1)] + O(t⁴). The second eigenvalue is 1/p at zero and stays uniformly below one in magnitude near zero. Substituting t=u/√J, the bounded analytic eigenvector factor tends to one after normalizing at zero, so the moment generating function tends to exp((p+1)u²/[2(p−1)]). This proves the normal limit for S/√J even with the odd endpoint fixed.

## Folding and the rare extra valuation

Except at n=p^J, the exact stagewise formula is e_J=max(b,J+v_p(n)−b), where b=(J+S)/2. Hence 0≤e_J−(J/2+|S|/2)≤v_p(n). The tail of v_p(n) is bounded by a geometric tail uniformly in J (count multiples of each power in the block), so the difference divided by √J vanishes in probability. The lone initial power has exponentially small weight. This proves the folded-normal statement. The sign chain has covariance p^(−h) at distance h, so E S²=O(J), also after odd conditioning by bounded reweighting. Together with the bounded second moment of v_p(n) this gives uniform integrability of the rescaled excess and proves the displayed mean. The reusable distinction is that averaging the two marginal axis exponents gives J/2, while taking their **maximum** leaves a nonzero √J correction.
