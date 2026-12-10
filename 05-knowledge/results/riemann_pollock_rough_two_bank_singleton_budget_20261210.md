# A rough composite bank needs only (log X)^(3/4) fixed singleton indices

December 10, 2026. The [sharp prime-center budget](https://github.com/eliottcassidy2000/math/commit/dbbb4588072e25438396f12e4db63d2ca64a479c) needs at least order (log X)^(3/2) singleton indices. Allowing squarefree composite pair centers, a bank of order (log X)^(3/4) singleton indices suffices. More generally, with R=X^(1/3) and L=log X, throughout

    C L^(3/4) ≤ J ≤ R/100

one can take J singleton indices and K≍R√L/J centers and represent a fixed positive proportion of [X,2X]. The indices are fixed before seeing a target, but need not be consecutive. The universal counting lower bounds are KJ≫R√L and J≫√L, so only the product is sharp so far.

## Randomly thin two fixed populations

For J≥C' L^(3/2) use the prime theorem. Otherwise set Y=floor(R/100), and form the same [rough composite population](riemann_pollock_rough_cofactor_quarter_log_20261210.md) with q≤Z=X^(1/100), prime factors of q above z=exp(L^(1/4)), q>1 squarefree, and p prime, a=qp∈[Y,2Y]. Write S=L^(1/4) and M≍Y/S for the population size. Independently choose uniformly a K-subset of centers and a J-subset of the integer candidates c in [2R,2.01R]. Take K=ceil(R√L/J) with the implicit constant in the lower bound on J large enough, so K≤M.

Use the representation strings

    T(c)+4T(a)+a s,    s=u²+v²≤(a−1)²,    T(x)=(x³−x)/6.

All the strings lie in [X,2X] and have ≍Y²/√L distinct members by the Landau estimate. Count each target with its multiplicity across pairs (a,c), but only once per string. The first moment is ≍KJY²/√L≍X for every choice of the two banks. It suffices to bound the expected second moment by O(X).

## Full-population pair estimates

For distinct centers and the same singleton, the [rough gcd energy and prime averages](riemann_pollock_rough_cofactor_quarter_log_20261210.md#same-singleton-different-marked-primes) bound the sum of overlaps, per fixed c, by O(M²Y/S). Those estimates apply unchanged at this Y: the total determinant-weighted gcd energy is O(M²L/S), and the pair sieve costs O(Y/L) times the weighted gcd.

For distinct centers and distinct singleton indices, the full sum is O(M²R²Y/L). To see this, separate the two cases:
* For different marked primes, gcd(a,b)≤Z, so the long progression in c used for the [nonzero-gap averaging](riemann_pollock_composite_center_gcd_energy_20261210.md#different-singleton-indices) still has polynomial length. Sum its estimate over |c−d|≤O(R), using the same O(M/d) weighted divisibility bound for cofactors. The zero-determinant term is O(RYZ) per pair, negligible since ZL=o(R).
* For the same marked prime, the number of center pairs is O(YZ/L), by summing the elementary prime count O(Y/(L max(q,q'))) over q,q'. Here it is enough to use the pointwise singular-weight bound O(log L). For each nonzero h, there are at most gcd(g,h)2^ω(g) compatible residue classes of c modulo g=gcd(a,b), each with O(R/g) candidates because g≤2Y. Since ∑_(h≤O(R)) gcd(g,h)≪R·2^ω(g), the per-pair overlap sum is at most (R²Y/L)X^o(1); the zero determinants contribute O(RYg) and fit the same estimate. The polynomial saving in the pair population makes this part negligible, since YZ/L=o(M² X^(−c)) for some fixed c>0.

For the same center and different c,d, use just the marked prime p|a. If the gap h is not divisible by p, there are at most two root classes mod p for T(c+h)−T(c)≡0; if p|h there are at most O(R) candidate c. Consequently there are O(R²/p+R) possibly colliding ordered pairs in the full singleton interval, each having overlap at most O(Y²/√L). This estimate does not require choosing a transversal of singleton residue classes.

## Second moment after thinning

Two distinct centers and two distinct singleton indices survive with probability at most a constant times (K/M)²(J/R)². Their expected contribution is therefore O(K²J²Y/L)=O(X). For distinct centers and the same singleton, the contribution is O(K²JY/S), which is at most the preceding bound because J≥CL/S. For the same center and different singleton indices, using p≥Y/Z gives expected contribution

    O(K(J/R)² (R²Z/Y + R) Y²/√L),

which is o(X) since J is polylogarithmic in the new range. The diagonal contribution is the first moment. Some deterministic choice of the two banks thus has the required second moment bound. By Cauchy–Schwarz it covers ≫X distinct integer targets.

The lower bound KJ≫R√L is the per-string capacity argument, independent of whether centers are prime. With no primality restriction there are still only O(R) usable centers, which gives J≫√L. The interval between exponents 1/2 and 3/4 for the unrestricted singleton budget remains open.
