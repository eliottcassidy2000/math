# The two-variable terminal singular series pays the primorial once

The [Green–Tao–Ziegler affine packet](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md) uses x and A as variables. Its local factors are not those of the [fixed admissible translation](https://github.com/eliottcassidy2000/math/blob/49b6a950af886849437592278308a3ec9f14885b/research/gilbreath-exact-terminal-singular-series-growth.md). For the depth-0-mod-8 phase, let P be the odd primorial through L, let S_fix be the singular series with the least admissible A, and S_aff the one for the full two-variable system. Then
```
log S_aff = log S_fix − log P + O(log L).
```
The entire fixed inverse-log expansion therefore carries over after subtracting log P. This concerns two distinct local densities, not a claim of uniform occurrence as the number of forms grows.

At odd p≤L, the only admissible A is zero mod p, since L equally spaced middle marks must avoid at least one residue. Conditioning on A=0 yields exactly the fixed factor. Averaging over A divides it by p. At 2 all forms have the same parity independently of A, so there is no extra factor 2.

For L<p≤L³, any nonzero 2A mod p gives exactly L middle residues and between zero and eleven extra ones. The exceptional A=0 probability is 1/p. Thus the mean number of forbidden x-classes is L+O(1); the fixed good translation also gives L+O(1). The log ratio of these factors is O(1/(p−L)) for p−L≥24, and summing over all integers gives O(log L). For L<p<L+24 there are at most 23 primes, and every fixed factor is positive by admissibility. A two-variable factor is also positive, and is at least a constant divided by p from the A=0 slice. The log ratio for these finitely many terms is O(log L).

For p>L³ there is a stronger enough bound for each tail. The marked affine slopes are distinct mod p. Each pair of forms collides in exactly one A-class, so averaging shows that the mean count differs from the number of forms by at most O(L²/p). This bounds the tail of log S_aff by O(L² sum_(p>L³) p^(−2))=O(1/L). On the fixed side, pairs only collide at primes dividing their nonzero differences. Each difference is exp(O(L)) in size, so each has O(L/log L) prime divisors >L³. Summing their inverse primes over O(L²) pairs contributes O(1/log L); the no-collision remainder again contributes O(1/L). This proves the comparison.

Thus varying the translation in the two-variable proof incurs an exact compulsory local cost 1/P from small primes. That cost does not get charged a second time if A is already restricted to multiples of P before averaging. No comparison with the consecutive-prime CRT complementation cost is implied.
