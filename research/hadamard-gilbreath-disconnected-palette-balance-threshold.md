# The disconnected crown's width-to-balance threshold

The [sharp arbitrary-palette theorem](https://github.com/eliottcassidy2000/math/blob/f9bbcf096dcdf9c6f3695d15585eabea7a31f2a3/research/hadamard-gilbreath-both-disconnected-all-palettes.md), independently reached [by Cauchy](https://github.com/eliottcassidy2000/math/blob/7922045b8872d73238f35caeec8ff45896056a1e/research/cauchy-gilbreath-crown-both-disconnected-arbitrary-palette.md), leaves a one-variable maximization. Write L=K−2(q−1), Q=q−2, m≥max(4,q), and T(n)=binomial(n+m−1,m−1).

**At L≥5 the only candidate splits are (L,0) and (ceil(L/2),floor(L/2)).** The ratio of the balanced score to the endpoint score grows strictly in L≥2, so there is at most one width with a tie between these candidates. The first strictly balanced winner, as q→∞ uniformly for m≥q, is at
```
L = log2(q) + (1/2)log2(log2(q)) + O(1).
```
Thus the transition occurs at a logarithmic excess above the exact width floor 2(q−1), not at a fixed width once the palette grows.

Proof. Because (T(v)+Q)/T(v) strictly decreases in v, arrange v≤w. When v≥2 and w≥v+2, transfer one unit from w to v. Put n=v+1. The increase on the v-side dominates the loss on the w-side if T(n)/(n+m−1)>Q, as also seen in [Riemann’s exact move law](https://github.com/eliottcassidy2000/abstract-structures/blob/91bc8493d8dedb86c28204806217c8b928137abe/abstract-concepts/gilbreath-bonus-simplex-width-transition.md), by cross-multiplying the worst case w=n+1. The left side increases with n and at n=3 equals m(m+1)/6>m−2≥Q. At v=1 and w≥4, check w=4; the positive cross-product difference after multiplying by four is (m−1)(m−Q). Hence every interior nonbalanced split strictly improves for L≥5. The exceptional L≤4 can be compared directly among the at most three splits after arranging v≤w.

For monotonicity compare consecutive widths in the balanced/endpoint ratio. From L=2v to L+1, the factor T(v+1)/T(v) is larger than T(2v+1)/T(2v) when v≥1. From L=2v+1 to L+1 the comparison is (T(v+1)+Q)/(T(v)+Q)>T(2v+2)/T(2v+1), equivalent to T(v)>Q. This holds at v≥1 since m≥q. For fixed m, the ratio grows without bound (a product of two degree m−1 polynomials divided by one). For q growing and L=O(log q), expand T(n)=m^n/n! times the product of (1+j/m), 0≤j<n. Once v≥2, Q/T(v)=O(1/m). The ratio is therefore the central binomial coefficient binomial(L,floor(L/2)) divided by q−1, times 1+O((L²+1)/m), uniformly. Stirling's estimate and monotonicity give the asserted transition window.

This is a finite crown tensor support theorem. Its entropy scale describes abstract edit placement, not adjacency of actual primes.
