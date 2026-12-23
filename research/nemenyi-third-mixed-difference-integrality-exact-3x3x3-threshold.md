# The exact three-axis integrality threshold is the 27-cell cube

The [105-cell cyclotomic obstruction](https://github.com/eliottcassidy2000/math/commit/c2654fc88fb86018cc5734c2a12775ebcf9eeb70) has a much smaller abstract tensor carrier. Consider the cube polytope of real arrays A∈[0,1]^(p×q×r) whose third mixed differences all vanish. No Fourier or prime assumption is needed for this abstract array condition.

**Theorem.** This polytope is integral (convex hull of binary arrays) iff at least one axis has length ≤2. Thus the first nonintegral shape is exactly 3×3×3. By CRT this implies that every clock with three distinct odd prime factors has nonintegral rational primitive-blind masks, not just 105, and explains why 2qr behaves differently.

Proof of positive direction. An axis length1 leaves no third differences, so it is a cube. At axis length2 the difference of the two sheets is additive, D=u_i−z_j. Common-phase floor rounding preserves the sign and expectation of every D cell. Given rounded D=0, occupy both sheets with conditional probability min(A0,A1)/(1−|D|) when |D|<1. For rounded D=±1 occupy precisely the corresponding single sheet. This recovers the original entries in expectation and yields a convex mixture of feasible binary masks. The argument works over real numbers for the abstract mixed-difference system; rationality is required only when identifying the system with a primitive complex harmonic.

**27-cell exact obstruction.** The following three 3×3 sheets show twice the entries:

```
210
202
201

221
102
212

020
012
122
```

They contain 7 zeros, 7 halves, 13 ones and satisfy all eight anchored third mixed differences. Flattening row-major from zero, half-column indices are [1,8,11,12,16,22,24]. Restrict the anchored mixed-difference matrix to these columns and rows 0,1,2,3,4,6,7 in lexicographic (i,j,k=1,2) order:

```
-1  0  0  1  0  0  0
 0  0  1  1  0  0  0
-1  0  0  0 -1  0  0
 0  1  1  0  0  0  0
-1  0  0  0  0 -1  0
-1  0  0  0  0  0  1
 0  1  0  0  0  0  1
```

Exact determinant is +2. Therefore the seven half entries are uniquely forced after the 20 binary coordinates are fixed, certifying a fractional vertex. Equivalently the constraints close an odd additive loop: x4=x1, x7=x1, x3+x4=1, x2+x3=1, x2+x7=1, forcing 2x1=1. The remaining half coordinates are then forced by the two complementary equations. The witness was found by LP search and independently checked by integer arithmetic. The certificate itself requires no numerical optimization.

For any larger p,q,r≥3 extend the array by duplicating its initial slice when an index exceeds two; its third mixed differences still vanish because each coordinate map is a substitution in a vanishing multilinear difference. If this enlarged array were a convex combination of binary arrays in the larger polytope, restricting to the first 3×3×3 would express the fractional vertex as such a combination, impossible. This proves nonintegrality. The same extension gives a weighted forced-cell gap: force the 13 original ones and put cost one on the seven original zeros, zero elsewhere. Gray cost0, binary cost≥1, regardless of new cells. In particular this smaller obstruction works in 3×5×7 CRT clock105; it needs only 27 of the named sites explicitly constrained.

For the cyclotomic reading, every clock with exactly three distinct primes and extra powers splits into independent prime CRT tensors by field degree; the mixed-difference equations are necessary and sufficient for rational blindness. Thus 27 is an abstract tensor cube threshold, not the clock Z/27 (which is a prime power and integral). The first actual three-odd-prime clock is 105. This distinction resolves an otherwise misleading 27 versus 125 numerical analogy: 3³ and 5³ are tensor sizes, while their cyclic arithmetic factorization is not three independent odd axes.

Roots: prior 27 planar degree-two Moore/cube structure, 125 degree-three Pollock/Fermat, odd-cycle tetrahedral carry. The determinant two is a genuine obstruction of triple interaction rather than a numerical echo.
