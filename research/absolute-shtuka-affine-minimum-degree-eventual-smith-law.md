# One marked Smith depth gives the eventual minimum Frobenius degree

In the [compatible affine model](./absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md), take any A∈M_r(Z_p) and constant c, and let T(x)=Ax−c. The minimal unramified degree allowing a solution modulo p^k is always a **power of p**. Moreover it eventually either stabilizes or grows by *exactly one factor p per digit*. In the growing case, the transition maps between optimal solution sets are surjective throughout the eventual regime, and a single marked Smith test describes every such set.

## Discard the part where the eigenvalue 1 is absent

Over F_p split the characteristic polynomial into its (X−1)-primary factor and the coprime remainder. Hensel factorization and the same Bézout–Cayley–Hamilton argument as in [Euler's singular-core theorem](./absolute-shtuka-affine-frobenius-periodic-core-singular.md) give integral invariant summands, of ranks b and r−b. On the remainder, A−I is invertible, so there is a unique fixed point. In fact it is the only point that can have p-power period: A^(p^j)−I on this summand is invertible modulo p, since modulo p the polynomial is (X−1)^(p^j). On the primary summand append the constant coordinate 1, obtaining
```
M = [ A_1  −c_1 ]
    [  0     1  ].
```
Its mod-p reduction is unipotent, so at every precision its order is a power of p. In particular every periodic point projects there to a point of p-power period. Replacing its remainder coordinate by the unique fixed point realizes that period in the full space. Hence the minimum is always pure p-power, and at that minimum all remainder coordinates are forced.

## The one high-depth test

Choose s so that M^(p^s)≡I modulo p (modulo 4 when p=2), and put U=M^(p^s). Let H be the largest h such that (U−I)(x,1)≡0 mod p^h has a solution, allowing H=∞. This is **one marked Smith read**: write (U−I)(x,1)=(Bx−d,0), take Smith form of B, and transform d in the same frame. H is the least valuation of a transformed d_i strictly below its corresponding Smith valuation, or infinity if there is no such coordinate. For a zero diagonal the Smith valuation is infinity.

For all j≥0 and vectors v, including v=(x,1),
```
v_p((U^(p^j)−I)v) = j + v_p((U−I)v).
```
Indeed for V sufficiently close to I the binomial expansion of V^p−I factors as p(V−I) times an integral matrix congruent to I modulo p. The last binomial term after division by p is integral and divisible by p under the stated modulus (including p=2). The multiplier commutes with V, so iterating multiplies by an integral automorphism and a scalar p^j, preserving the exact vector valuation apart from j. No determinant estimate is needed.

If H<∞ then for **every k>H** the least unramified degree is exactly
```
p^(s+k−H).
```
Smaller powers below p^s cannot work because they would already make U fix a point at precision k>H; the larger powers are priced by the exact vector valuation identity. At every such k the optimal points are exactly the inverse image of the same set X_H={x mod p^H : Bx=d mod p^H}, on the primary summand, with the other summand forced. Therefore there are |X_H|p^[b(k−H)] optimal points and every optimal point has p^b next-digit lifts. Each orbit has the full minimal degree, so each orbit has p^(b−1) successor orbits. This extends the [one Jordan block tower](./absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md) to arbitrary constant affine systems in the growing regime.

If H=∞, the minimal degree is bounded by p^s. More precisely it eventually equals the least p^j, j≤s, for which (M^(p^j)−I)(x,1)=0 is solvable integrally. Compactness or the finite Smith test excludes each smaller exponent at some finite precision. The finite early rungs k≤H, when H is finite, can be read by individual Smith tests for j≤s. Their transition maps need not all be surjective. For example take A=diag(1+p³,1+p), c=(p²,0). The minimum degrees at precisions one and two are both one, but an optimal point with second coordinate a unit at precision one cannot lift at degree one to precision two. This does not obstruct the eventual laws above.

## Archive connections

- [Prime-power returns' invisible height register](./witt_prime_power_returns_exact_invisible_height_register_20261215.md) motivates reading the transformed forcing in its named coordinate rather than just the return Smith spectrum.
- [Golden 11/89 comparison frame](../05-knowledge/results/absolute_golden_11_89_square_frame_trace_jets_20261209.md) distinguishes a stable marked full lattice from a line read. Here the Hensel summand and the actual marked vector play distinct roles.
- [Leading Lucas wheel on Gilbreath plateaus](./gilbreath-positive-depth-plateaus-leading-lucas-wheel.md) retains the exact binomial obstruction before passing to multiple depths. Here the binomial step gives an exact linear valuation gain only after the designated modulus is reached.

This is a constant-coefficient local theorem over unramified p-adic rings. It does not create arithmetic Frobenius across primes or a global height inequality.
