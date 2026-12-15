# Project 11: height of one common marked kernel output

The [sharp guard-digit test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e6ee3030d75d6b5a323ed91ff4ec9929be0f6552/sources/post-factor-kernel-output-sharp-guard-digits.md) and [simultaneous kernel repair](https://github.com/eliottcassidy2000/math/blob/75f0eb82f59902d3482119780b24d4cc1f2cddaf/research/project11-sharp-precision-guard-marked-kernel.md) deal with one common integer constraint matrix. Once sharp guards pass, the following gives the archimedean cost for a scalar marked output, distinguishing output size from the size of a witness carrying that output. It does not furnish a common Witt presentation.

## Exact usable modulus

Write K = ker_Z A, P:K→Z, and P(K)=gZ with g>0. At a checked prime p suppose the actual output is prescribed to accuracy p^h. On writing the integral output as gt, the admissible t form one residue class modulo

```
D = product_p p^max(0,h_p-v_p(g)).
```

Indeed divide by the p-adic thickness of g, then by its unit. If h does not exceed the thickness, every valid report is zero and the prime places no condition on t. CRT therefore selects a ray of output integers without paying either guard digits or intrinsic output thickness a second time. The zero-image case simply has output zero.

## A sharp real slope, with only a transverse integer rounding cost

Put K0 = K intersect ker P. Let lambda be the minimum infinity norm of a real x in ker_R A with Px=g. Let rho be the covering radius of K0 in its real span in the same infinity norm, zero for the trivial lattice. A usable upper bound for rho is half the sum of the infinity norms of any integral basis of K0, by centered coefficient rounding. For the minimum integer witness height H(t), one has

```
lambda*|t| <= H(t) <= lambda*|t| + rho.
```

The lower bound is the real relaxation. The real minimizer and any chosen integer witness for t differ in the real span of K0. Move the integer witness by the nearest lattice point to their difference. This both preserves the exact output and gives the upper bound. In particular the coefficient of |t| is the exact asymptotic slope, with a bounded rounding term independent of t or the prime window. No solve-and-round step on the whole source lattice is necessary. The matching dual expression is

```
lambda = max {g*c : ||c*P + y*A||_1 <= 1},
```

where P is a row on the original input and y is a real row on the equations. The inequality follows by evaluating on the affine fibre. Equality follows from finite-dimensional linear programming duality applied to minimizing an envelope for the absolute values of that fibre's coordinates.

For the centered representative t0 mod D, the global best witness lies among just the CRT representatives with |t| <= |t0|+rho/lambda. Ties are allowed. This is a finite explicit reduction, and if the gap to the next absolute representative (other than a sign tie) exceeds rho/lambda, the center wins. For each representative the shortest witness is a closest-vector problem in the actual integral K0, not its reduction or a coordinatewise independent search.

## Two sharp reasons the height must be proved separately

1. Set x0=0 and x_(i+2)=x_(i+1)+x_i up through x_n, and mark output x1. The equations have a maximal minor of determinant ±1 on columns x0,x2,…,x_n: the recurrence solves in lower triangular order. Thus every prime has zero guard and the output image is primitive. Yet the unique lift of output t has x_i=F_i t, hence exact height F_n|t|. In terms of our earlier Fibonacci transfer, the mark propagates as a two-coordinate frieze, and its expanding golden eigenline produces exponential archimedean cost without any bad local Smith factor. Even all entries of A belong to {-1,0,1}. For CRT take D>=3 and t=1 mod D to force minimum height F_n.
2. Even the *centered output* can be the wrong choice. Take a free two-dimensional kernel and output P(x,y)=2x+(2k+1)y with k>=2. Impose t=2 mod 3. The centered output t=-1 has minimum witness height k: y is odd, and y=-1 yields x=k. The choice y=1 gives x=-(k+1), and other odd y cost more. The equally valid output t=2 has the witness (1,0), optimal height 1. Thus the ratio between shortest-output repair and shortest-witness repair is unbounded. The transverse rounding term is real work, not a loose proxy for guard digits.

## Source interface

The [Lean transfer reading](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/126eed284ccdbe3e7d7ef0791abbd16f1843a9e2/Edition/P/ExplicitBounds/P/PrimeSelectionTransfer.lean) passes both coordinate height estimates and lowered-system validity to the imported selector. The Fibonacci family shows why these are logically separate interfaces even when marked-output congruence is exact at every selected prime. The [prior short slack determinant](https://github.com/eliottcassidy2000/math/blob/eda0dee9f55cff894540bd513445b41069dbf636/research/project11-slack-named-packet-union-and-ray-decoder.md) is an example where the archimedean part really is controlled, but on one named coordinate. For a source application, pick P to retain exactly the terms consumed by the next step, then prove a short basis or a small real quotient norm with transverse rounding in the actual shared chart.

Exact replay checks the centered-output example for k=2,…,101.
