# Pythagorean rotations give exact Pollock height certificates

The [solid parity dictionary](https://github.com/eliottcassidy2000/math/blob/24d51dd70c570ba666a6431a4c7fccfb91e5147d/research/erdos-cubic-parity-three-five-and-square-sum-tetrahedron.md) locates the rhombic-dodecahedral (FCC) and truncated-octahedral (BCC) width lattices. The [Pythagorean ternary-tree archive](https://github.com/eliottcassidy2000/math/blob/13bf5e72ddb987411a17814a3e1c03980441c56e/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md) provides rational directions. The [reflected-chart height law](https://github.com/eliottcassidy2000/math/blob/main/research/pollock-moore-two-three-direction-square-box-height-law.md) explains why a local quadratic representation need not lie in the index box. The new result is a **constructive** way to move a given square representation into that box when the residual has a specified fixed square factor. It is not an unrestricted Pollock proof.

## Exact fixed-factor theorem

Let B≥1 and A≥0 be integers, T(n)=n(n+1)(n+2)/6 and O(n)=(2n³+n)/3.
- **Five tetrahedral summands.** Suppose N=4T(B)+T(A)+(B+1)Q, with 0≤Q≤7B²/4, 5^16 dividing Q, and Q/5^16 a sum of two integer squares. Then N is a sum of at most five nonnegative tetrahedral numbers.
- **Seven octahedral summands.** Suppose N=6O(B)+O(A)+4B Q, with 0≤Q≤2B², 5^32 dividing Q, and Q/5^32 a sum of three integer squares. Then N is a sum of at most seven nonnegative octahedral numbers.

These are height statements, not just local density statements. A sum of squares of the quotient can be supplied by any method; for the three-square case Legendre's criterion is exactly the usual obstruction 4^a(8b+7). At Q=0 the offsets are all zero. For positive Q the argument below works uniformly, including when the squarefree part of Q is small.

## A certified Pythagorean angle mesh

Use the rotation with cosine 3/5 and sine 4/5, and allow integer quarter-turns and signs. In a coordinate plane, the angles k·arg(3+4i) modulo π/2 for −8≤k≤8 give a mesh with every consecutive gap <2/15 radians. This can be checked without numerical trigonometry: reduce (3±4i)^|k| by a quarter turn to the first quadrant; take the endpoint (0,1) for the wrap. The exact angle order is
```
0, -5, 7, 2, -3, -8, 4, -1, -6, 6, 1, -4, 8, 3, -2, -7, 5, end.
```
For successive rays the tangent of the angular gap is cross product divided by dot product. The largest reduced quotient is 32125393/242017776 < 2/15. Hence each desired rotation is within 1/15 radians of one with denominator dividing 5^8. The same mesh is available in each coordinate plane.

For two squares, aim at the direction (1,1)/√2 in one such plane. On a unit vector the coordinates of an approximation within angle 1/15 have magnitude at most (1+1/15)/√2, which is <(7/4)^(−1/2). Start with a representation of Q/5^16 and multiply by 5^8 before rotating; the resulting coordinates are integral and have magnitude at most B.

For three squares, first choose a coordinate plane containing the largest absolute coordinate, and use an exact rotation to set one of its coordinates to 1/√3 for the normalized vector. The plane has enough radius because the largest coordinate already has magnitude at least 1/√3. Then rotate the other two coordinates to equal positive values, keeping the fixed coordinate. This produces the balanced direction in two rotations. Replace each with a mesh rotation: angular error is at most 2/15, since one approximation moves any unit vector by at most its angle error, and exact rotations preserve angular distance. At angle at most 2/15 from the balanced direction, every absolute coordinate is at most
```
1/√3 + (2/15)√(2/3) < 1/√2.
```
This is the decomposition along the balanced unit ray and its orthogonal projection. Start with a representation of Q/5^32 and multiply by 5^16; after both rational rotations the coordinates are integral and fit the box |x_i|≤B.

Now use the exact identities
```
T(B+x)+T(B−x) = 2T(B)+(B+1)x²,
O(B+x)+O(B−x) = 2O(B)+4B x².
```
Two or three antipodal pairs and the singleton at A finish the representations. The offset parities are preserved up to a coordinate permutation: (3,4,5) rotations have odd diagonal and even off-diagonal numerator and odd denominator, while quarter turns only swap or negate coordinates. Hence for three squares Q≡2 mod4 the offset has two odd entries (the FCC plane), and Q≡3 mod4 it has all three odd (the BCC line). For even tetrahedral Q the two offsets have the same parity, so they also belong to the signed four-slot chart via the half-sum and half-difference. This is a literal parity transport, not an identification of the two solids.

## Approaching the entire geometric box

The exact factors above trade the size of the divisibility assumption for a small finite mesh. For every fixed η>0 the same construction works up to (2−η)B² or (3−η)B² respectively, with 5^(2L) dividing Q for a sufficiently large fixed L depending on η and on the dimension. Indeed the angle θ=arg(3+4i) is an irrational multiple of π: if it were rational, the rational number 2cos θ=6/5 would be the sum of roots of unity, hence a rational algebraic integer, impossible. Its integer multiples therefore give arbitrarily fine finite angle meshes. In dimension two one selected rotation is enough, and in dimension three use two and reserve a factor 5^L in the starting vector to pay for both denominators. The geometric upper limits themselves come from the sum of squares in the box.

The missing Pollock step is now explicit: these are sufficient conditions on the *actual residual* after choosing the integer centers B and A. There is no proof that one can choose such centers for every target N while preserving both the factor and the height bounds. The Fourier/local-chart results do not supply that choice automatically, and the earlier small-shell and dyadic obstructions remain relevant. The present shift is to controlled exact solutions in a larger height range without assuming angular equidistribution.
