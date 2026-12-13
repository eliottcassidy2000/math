# Equality at 64 additive addresses: all 1,395 masks are common eight-fiber partitions

The [unrestricted minimum at 64 rows](https://github.com/eliottcassidy2000/math/commit/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90) is 224 bad comparisons. Every minimizer is a three-bit pullback, up to a comparison-invisible correction. Thus the finite problem admits an exact count of masks and assignments, not just a minimum. The mechanism also characterizes equality in the [one-rigid-half cross-cost bound](https://github.com/eliottcassidy2000/math/commit/94ea61d69056a21195ae0c7bdd45b4941b417a42) for a half of any binary size m divisible by eight.

## Equality in the eight-fiber affine-distance test

Translate the rigid half to H={t=0}, and let pi:H→F2^3 define its eight equal fibers, each of size r=m/8. Its error mask consists of all pairs within each fiber by hypothesis. As in the cross-cost proof, compare with the three-bit pullback on both halves, and remove a comparison-invisible correction so that the covectors on H restricted to H are the reference covectors. The remaining last coordinate of the deviation on H is a Boolean function b(y). On the opposite half, each row x with three-bit label a=pi(x without its last coordinate) contributes its own affine function g_x(y) to the cross error
```
b(y) + delta_a(y) + g_x(y).
```
Here delta_a is the indicator of fiber a. Let d_a be the distance of b+delta_a from the affine Boolean code on H. Since the affine distance of delta_a+delta_{a'} is 2r for a≠a', we have d_a+d_{a'}>=2r. Each a occurs on r opposite rows, and equality in the cross bound 8r² forces equality in every pair inequality as well as nearest-affine decoding at every row. In particular every d_a=r.

An invisible constant plus alternating correction can subtract an arbitrary affine function from b: for its linear part beta add the alternating form beta(y)t'+t beta(y') and use a constant for the intercept. Normalize so that b+delta_0 is the indicator of an r-point set W. For a≠0 write k=|W intersect (fiber 0 union fiber a)|. Then b+delta_a has weight 3r−2k. Its distance from zero is r only when k=r. Its distance from any nonzero nonconstant affine function is at least 4r−(3r−2k)=r+2k, because such a function has weight 4r; the constant one is farther. Therefore d_a=r implies k is either 0 or r. If W meets fiber 0, this forces W to be all of fiber 0 (otherwise a fiber not containing one of its other points gives intermediate k). If W avoids fiber 0, each nonempty intersection of W with a fiber must contain all of W. Thus W is one full fiber, say fiber s, and b=delta_0+delta_s.

For a=0 or s, the nearest affine function is zero. For a different label, b+delta_a is the union of the three fibers 0,s,a. A nearest affine must have support a half containing those entire fibers, so its normal vanishes on ker pi and descends to the unique affine plane through 0,s,a in F2^3. The fourth fiber in the plane is a+s. (When s=0 every nearest affine function is simply zero.) Hence all cross errors at a row of label a occur precisely against fiber a+s.

## The crossing also fixes the other half

The global three-bit map Pi(y,t)=pi(y)+t s realizes this cross mask and the given mask on H. If two row assignments agree on both the H comparisons and all crossing comparisons, they differ only by a comparison-invisible constant plus alternating form. To see this, first remove an extension of their homogeneous correction on H; then the difference on each H row has only its last coefficient, b'(y). The crossing equations read b'(y)=Delta l_x(x+y) for each opposite row x, hence b' is affine in y. Remove the invisible constant and alternating correction for b' just described, leaving zero on H. Each opposite covector now vanishes on every direction x+y with y in H. These directions span the full space, so it too vanishes. This proves equality in the cross-cost bound already forces a global pullback, without knowing the opposite half's cost in advance.

## The counts at 64

The 64-row optimum proof shows that a minimizer must have an optimal affine half: otherwise all 32-row halves cost at least 56. Both halves individually cost at least 48, so 224 forces equality in the crossing lower bound 128. The classification above applies. The error blocks of any minimizer are the eight cosets of ker Pi, a common three-dimensional subspace of F2^6. Conversely all such kernels occur. The Gaussian binomial gives
```
(63·62·60)/(7·6·4) = 1395 masks.
```
For each mask there are exactly 2^(6+binom(6,2))=2^21 covector assignments on the named addresses, because the kernel of the comparison map consists exactly of the common covectors plus alternating forms. Thus the total is 2,925,527,040 assignments.

The equality statement is distinct from a minimum proof in larger dimensions. Where an optimal rigid half is known to occur, it gives a precise rule for which half-profiles can coexist at the minimal crossing cost.
