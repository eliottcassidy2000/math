# Sharp uniformizer precision reconstructs all nine ramified cubic 3-adic fields

The [ambient conductor-ring normal forms](https://github.com/eliottcassidy2000/math/blob/3306b0acc94ec330daf9fcab14498032ae5c8b2b/research/gauss-hodge-wild-cubic-ambient-conductor-ring-normal-forms.md) capture only some of the field information. One can determine the sharp truncation depth at which the *unmarked ring alone* recovers the local field, without any spectral gluing data.

Use an Eisenstein uniformizer equation X^3+3aX^2+3bX+3c, c a unit, and normalize a new uniformizer T. The complete normal forms at the first field-determining truncation depths are
```
different d  depth m    normalized relation (mod T^m)
3            5          T^3+3+3bT=0, b=+1 or -1
4            7          T^3+3T^2+3=0 (noncyclic)
                        T^3-3T^2+3c=0, c=1,4,7 (cyclic)
5            8          T^3+3+9BT=0, B=0,1,2
```
The truncated ring is the quotient of Z_3[T] by the displayed relation and T^m. There are respectively two, four, and three isomorphism classes. The immediately preceding depth is insufficient in every row: at d=3 all agree at depth4, at d=4 the three cyclic fields agree at depth6, at d=5 all agree at depth7. Thus depth8 determines every wild cubic field, and the bound is sharp. The cyclicity bit from the crossed gluing can already be read at depth5, two digits before the ambient ring reconstructs the cyclic field.

## Why the normal form suffices to recover the field

Normalize the valuation by v(3)=1. For an irreducible cubic all three pairwise differences between its roots have the same valuation, since the Galois group is transitive on unordered pairs. The derivative product shows this common valuation is d/6. If an isomorphism O_1/pi_1^m → O_2/pi_2^m sends pi_1 to the residue of a uniformizer y, then v(f_1(y))>=m/3. When m>3d/2 at least one difference y-alpha_i has valuation>d/6. This root is unique: otherwise the ultrametric inequality contradicts the common pairwise valuation. Every automorphism fixing y must fix that unique root, so Q3(alpha_i) is contained in Q3(y). Their degrees are both three, proving equality. This is the elementary Krasner argument and applies at the three depths in the table.

## Normalization and uniqueness

At each listed depth a new uniformizer has form y=epsilon pi+beta pi²+O(pi³), epsilon=+1 or -1, beta mod3. Scalar coefficients are read modulo the precision of their monomial. The different exponent is determined by the distinct valuations of the derivative terms: d=3 iff b is a unit; d=4 iff b divisible by3 and a a unit; d=5 iff both a,b divisible by3.

At d=3 and depth5, pi³=-3c-3b pi since the quadratic term vanishes. The cube of y is epsilon³ pi³ modulo pi^5; the linear coefficient in the y relation is b (epsilon²=1). Normalize c to 1 via the sign epsilon. This leaves b=±1, invariant under every allowed uniformizer change. At depth4 the linear term vanishes, erasing the distinction.

At d=4 and depth7, normalize c=1 mod3 via the sign; then a=1 or -1 mod3 and the sign is fixed. The term 9pi is killed, so the original b disappears. For y=pi+beta pi²,
```
y³+3a y² = -3c + 9 beta(c²-2ac)  mod pi^7.
```
The beta³ pure cube contributes 9 beta c²; the cross term from 3a y² contributes -18 a beta c. Higher uniformizer terms have no effect at this precision. Hence the new c is c-3 beta(c²-2ac) mod9, while a is invariant. At a=1 the coefficient is a unit modulo3, so normalize c=1. At a=-1 it vanishes modulo3, so all three values c=1,4,7 remain distinct. By the marked cubicity test (discriminant unit part -ac), exactly the latter three cases are cyclic. At depth6 the constant's 9-digit is killed, explaining the three-way ambiguity.

At d=5 and depth8 the quadratic term is killed, and the equation becomes pi³+9B pi+3c=0, with B=b/3 mod3. Normalize c=1 mod3 by the sign. For y=pi+beta pi²,
```
y³ = -3c+9 beta c²-9(B+beta c)y mod pi^8.
```
Here the mixed term 3 beta pi^4 gives the new linear digit and the pure cube beta³ pi^6 gives the constant digit. The other terms have depth at least8. Thus the change sends (c,B) to (c-3 beta c²,B+beta c). There is a unique beta mod3 normalizing c to1 mod9; thereafter B mod3 cannot change. All three forms occur. At depth7 the linear term disappears and beta can normalize c with no remaining choice.

A unital truncated-ring isomorphism fixes the scalar integers, takes the maximal ideal to the maximal ideal and hence sends a uniformizer to such a y. The calculations exhaust the relevant coefficients of every possible uniformizer. Conversely the normalized monic Eisenstein relation presents its integer ring; reducing by the indicated power gives the stated finite quotient. The normalized polynomial representatives are themselves Eisenstein and have the stated different exponents. Their real signatures are irrelevant to the local assertion; if desired, large negative changes to the linear coefficient at a sufficiently deep multiple of 3 preserve these local types and yield totally real cubic representatives.

## Cross-depth separation

At depth5, d=3 is separated from d>=4 by the invariant linear coefficient in the normalized cube relation. At depth6 the quadratic coefficient separates d=4 from d=5: it is nonzero at d=4 and zero at d=5 after sign normalization. Depth8 therefore classifies all nine across different exponents, even when the exponent was not previously given. The cyclic d=4 triple are three distinct local fields despite agreeing in abstract return group, conductor embedding type at depth5, and Galois displacement module at every scaled trace guard.

Three archive parallels: the named Prym inclusion versus its abstract kernel, the clock/cokernel distinction in the observation atlas, and the Paley-27 Heisenberg action that distinguishes matching finite group orders from actual marked actions. Here the coefficient's 9-digit records field identity even when the shallower spectrum has stabilized. This is local arithmetic reconstruction, not a geometric cycle-class statement.
