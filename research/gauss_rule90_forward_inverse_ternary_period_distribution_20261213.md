# Forward spatial Rule 90 periods and inverse shifted sizes coincide up to the ternary scale

Start with [the half-field and fresh-prime theorem](https://github.com/eliottcassidy2000/math/commit/b2c0538c4a9d0891d9323e3e8c5c1894ff7a40a9) and [the inverse norm](https://github.com/eliottcassidy2000/math/commit/79be4312ebb346e0f159eceff1640f9191fb2856). The all-scale factorization now has a direct temporal meaning.

Let λ_k have order 3^k in characteristic two, e=3^(k−1), q=2^e. Call D_k the order of λ_k+λ_k^(-1), the unshifted Rule 90 temporal multiplier at a primitive spatial 3^k mode. Since λ_k^q=λ_k^(-1),
```
(1+λ_k)^(q−1)=λ_k^(-1),
(1+λ_k)^(q+1)=(1+λ_k)(1+λ_k^(-1))=λ_k+λ_k^(-1).
```
The exponents q±1 are coprime. The first identity gives the complete q+1-side order 3^k; the second gives the q−1-side order D_k. Thus the exact inverse *shifted* ring size for time 3^k is precisely 3^k times the period of the primitive spatial mode on the *unshifted* 3^k ring. No conjectural factorization is involved. In particular the norm nesting makes D_j divide D_k for j≤k. The fresh-prime theorem gives strict increase at each k≥2.

**Period distribution, not just maximum.** On the spatial ring of odd size 3^k, the shift acts semisimply and its cyclotomic primary components have degrees φ(3^j)=2·3^(j−1) for j≥1. These factors are irreducible over F2 since 2 has full order modulo 3^j. The constant spatial component is killed by Rule 90. The others are invertible and the clock on a nonzero vector in component j has exact period D_j; this is scalar multiplication in one finite field. Therefore the even-parity subspace has exactly four states of period one (including zero), and for each 2≤j≤k exactly
```
2^(3^j−1) − 2^(3^(j−1)−1)
```
states of exact period D_j. The largest present spatial cyclotomic level determines the time period, since the periods nest and are distinct. The general starting state just loses its all-ones component at the first step.

For spatial 243 this gives D_5=2^81−1 and exactly 2^242−2^80 even-parity states at that period, by the prior exact inverse-shift certification. The other periods are 1, 7, 511, and 2^27−1. These are forward rule periods, not limits on how many prime guards must appear in any arithmetic cover.
