# The three-pair octahedral chart has a shared odd-axis hole

Write O(x)=(2x³+x)/3. The [dyadic integer chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_octa_dyadic_actual_short_interval_density_20261210.md) uses three centered pairs plus one singleton:
```
N = 6O(a) + O(c) + 4a(u²+v²+w²).
```
The three square directions are the genuine contribution of the paired ports. But before any length bound or three-square theorem can act, the singleton must land in the correct residue. If a prime p≥5 divides the center a, the chart misses exactly (p−χ_p(−3))/3 residue classes of N modulo p. These missing residues are *the same* for every such center, regardless of the chosen radii or the sizes of the positive indices.

## Count the singleton residues exactly

Let f(x)=2x³+x over F_p. Scaling output by the unit 1/3 does not change its image size. Write n_j for the number of output values with j distinct preimages. For x≠y, the equality f(x)=f(y) is exactly
```
x²+xy+y² = −1/2 .
```
This nonsingular affine conic has p−χ_p(−3) points: replacing x by 2x+y gives z²+3y²=−2, which splits as a product of nonzero linear factors in the split case, and is a nonzero norm fiber from F_(p²) in the nonsplit case. The conic meets the diagonal at d=1+χ_p(−6) points. Those are also the distinct critical roots of f. Their critical values are distinct (f(x)=2x/3 at a critical root); each yields exactly two distinct preimages, the double root x and simple root −2x. Conversely exactly two roots in a cubic fiber force a repeated root: after two field roots are factored off, the remaining linear root is in the field. Thus n₂=d, and counting ordered off-diagonal collisions gives 2d+6n₃=p−χ_p(−3)−d. Since p=n₁+2n₂+3n₃, the image has
```
n₁+n₂+n₃ = (2p+χ_p(−3))/3 .
```
Every represented output has a simple preimage: the only repeated-root case has the other simple root, and there is no triple root since p≥5. Hensel lifting therefore gives exactly p^(k−1)(2p+χ_p(−3))/3 represented classes mod p^k, with no new forbidden branches beyond the first digit.

## A menu obstruction, and why the 2–3 rail is exceptional

When p|a, both terms other than O(c) vanish mod p. For any finite menu in which every center has some prime factor ≥5, pick one such prime per center, then choose one missing singleton residue for each distinct chosen prime. CRT gives one full progression missed by the entire menu. More precisely if P is any hitting set of primes for the menu, a fraction
```
Π_(p in P) (p−χ_p(−3))/(3p)
```
of the classes mod ΠP is simultaneously missed. Example: the center 5 shares the singleton image {0,1,4} modulo 5 with every multiple of five; translating the center by a multiple of five does not improve this filter. No choice of marked radius trefoil or Petersen routing repairs a missing singleton address.

The 2–3 smooth centers avoid this obstruction. For powers of two, the difference quotient for O is odd in the 2-adic integers, so it permutes every dyadic residue ring. For a power of three use the restricted branch O(3x)=18x³+x; its difference quotient is 1 modulo 3, making it a permutation at every ternary precision. These two selections combine by CRT for mod 4a when a is 2–3 smooth. Thus the exact next construction question is to use those centers to keep the chosen singleton small *and* make the nonnegative square residue fit inside the actual safe ball. This is an obstruction to a common-center construction, not a counterexample to Pollock. [Brady's eventual seven-summand theorem](https://arxiv.org/abs/1509.04316) uses a different argument.
