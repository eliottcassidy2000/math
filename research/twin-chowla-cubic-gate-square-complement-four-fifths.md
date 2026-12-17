# Square-complement counting raises the uniform cubic gate range to 4/5

[Riemann's uniform primitive-gate count](https://github.com/eliottcassidy2000/math/blob/48982a91cd4d77966855374798aa420f7e254822/research/twin-chowla-sharp-lag-uniform-primitive-gate-range.md) gives a positive proportion for q up to a small multiple of X^(2/3). Keep the same four sharp-lag quotient gates and the same squarefree cubic family. For every fixed ε>0 we obtain the uniform asymptotic
```
# admissible odd starts with all four quotients squarefree = ρ_q T + o_ε(T)
```
through q≤X^(4/5−ε), where T is the number of starts of the fixed paired progression whose two starts both lie in the octave. Here ρ_q is the product of the four-gate local densities; as before it has an absolute positive lower bound. This counts nonzero Möbius gates, not their product signs.

## The large-square part

Write any one primitive affine quotient on the progression as L(t)=a+2bt. The odd part b of the slope is squarefree and b is comparable to √q, since it is q divided by one named factor of size comparable to √q. Also gcd(a,b)=1: at each odd p|b, the root puts p on the *other* quotient, so the present quotient is a unit. Throughout the admissible t interval, 1≤L(t)≤B, with B a sufficiently large absolute constant times X/√q.

For p²|L(t) and p>z, write L(t)=v p², so v≤B/z². Both p and v must be coprime to b. For each v, the congruence
```
p² ≡ a/v (mod b)
```
has at most 2^ω(b) classes even if one counts all positive integer p rather than primes. In each such class the number of p≤√(B/v) is at most 1+√(B/v)/b. As L is injective, this counts pairs discarded by a large square with multiplicity, which is sufficient for an upper bound. Summing over v gives
```
O(2^ω(b) [ B/z² + B/(b z) ]).
```
This is the complement to the standard prime-by-prime bound. For intermediate primes M<p≤z the standard single-class bound remains O(T/M+z) for one gate. The four-gate CRT up to M gives its local product times T with O(∏_{3≤p≤M}p²), and the limiting product differs by O(1/M). Choosing z=B^(1/3) gives the total absolute error
```
O(T/M + ∏_{3≤p≤M}p²
  + q^{o(1)} [X^(1/3) q^(−1/6) + X^(2/3) q^(−5/6)]).
```
Here 2^ω(b)=q^{o(1)} uniformly, using the product of the first ω(b) primes, and the factor is bounded for fixed b. The ratios of the two displayed powers to T≍X/q are respectively X^(−2/3)q^(5/6) and X^(−1/3)q^(1/6), both power-small with the asserted slack. Take M tending to infinity slowly; for instance M a sufficiently small multiple of log log X makes the fixed-wheel cost negligible. This proves the result uniformly, for either allocation.

## Three archive trails

- [Complementing before the squarefree gate](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md): invert to a short multiplicative coordinate, without dropping the gate. Here v is short precisely in the large-square part.
- [Paley/Golay exterior parity](https://github.com/eliottcassidy2000/math/blob/1e87ffecafaacf2cec2f2f6a9857495da079fbf4/research/paley-golay-octad-exterior-parity-at-23-and-31.md): the exterior mark must identify which partner carried the exception. Here the named shore supplies gcd(a,b)=1, not just a bound on the product q.
- [Frieze square-lag determinant](https://github.com/eliottcassidy2000/math/blob/4a3c91c8b8e779f238c2fb9538fdb1c0a051cd79/research/twin-chowla-balanced-cube-root-lag-sharp.md): the small-cubic-lag family supplies the same ordered progression throughout. The square-complement argument preserves that progression, but cannot evaluate its signed sum.
