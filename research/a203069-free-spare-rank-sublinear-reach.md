# One free XOR direction can also have vanishing positional reach

The [rank-cap prime-pair frontier](https://github.com/eliottcassidy2000/math/commit/f441eb380fd0256fa7130502c1ac2388ce3bffdd2ca) counts literal unordered repair pairs, not cached prime values. A [concurrent upper construction](https://github.com/eliottcassidy2000/math/commit/95dd3ac154d3d52591244bb3d93f2dda15b1545f) makes one spare dimension free along infinitely many widths. Here the spare direction is also **sublinear in positional reach**, with a quantitative bound. No additional carry word is introduced. The proof works for every fixed base kernel, not just the span of the first few prefixes.

Take any fixed parity-crossing binary kernel U in the lowest m bits. Choose b=m+1 to leave a zero spacer. For h>b put e=2^h−2^b, the even word supported exactly on bits b through h−1. On a board q=K2^h with K a power of two, enlarge U to U+<e>. The extra odd words are d=e XOR u for odd u∈U, and they have a zero at bit m above their old support followed by ones above the spacer. Thus **none is a prefix carry word**. The old marks retain exactly their original identity-order successor density, and by the established identity-order approximation the limiting A203069 density is likewise unchanged. This does not claim identical exact greedy successors at finite q.

Expanding s=d+2+2(x AND NOT d) gives every new odd pair sum in the form
```
(2t+1)2^h + C,    0≤t<K,
C = u+2−2^b+2a,  where a is any low-b-bit submask of NOT u.
```
The set of offsets C is finite and depends only on the original kernel. Choose a fixed h₀>b so all base numbers (2t+1)2^h₀+C are odd and greater than one, and for each choose an odd prime divisor. All the primes are ≤C_U K. Set h≡h₀ modulo the LCM of their 2-orders, and take h large relative to h₀. Every new sum then has a proper odd divisor. This is an exact **zero** contribution from the new pairs, not only a negligible cache contribution. The old pair cost is exactly what it would have been on the same board without e.

The [shifted-prime period bound](https://github.com/eliottcassidy2000/math/commit/e7c8690eeadeeebb5e6f7f2f1b3804e9f2342580) bounds the log of the period by O_U(K log log K/log K). Taking h in a congruent interval with that log scale gives, for Y=log log q,
```
K ≍_U Y log Y/log log Y.
```
All kernel words are below 2^h and the positional reach is at most 2^h+15. Thus there are infinitely many q where the enlarged kernel's total reach is O_U(q log log Y/(Y log Y)). In particular the rank-cap price at any fixed positive attainable profile with k prefixes can be realized at exact rank k+1 without a macroscopic reach penalty. When choosing "coverage at least alpha" in the k-prefix tier, select the first k prefix words to get the optimal 2^(k−1) literal-pair coefficient from the rank-cap theorem. This is a subsequence claim. It does not make two or more spare dimensions free or create more actual successors.
