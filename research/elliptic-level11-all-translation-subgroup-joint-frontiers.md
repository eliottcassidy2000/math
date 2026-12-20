# All four translation-subgroup frontiers on the level-11 point tournament

The [full-translation frontier](https://github.com/eliottcassidy2000/math/blob/766fdfbe0ce2c4204466f86704c862cd164a4277/research/elliptic-level11-joint-doubling-tripling-frontier.md) and [Euler's pure-five inequalities](https://github.com/eliottcassidy2000/math/blob/7f0b8626398d4c0764ad7ddfdc3940b1393bca77/research/euler-elliptic-pure-five-relation-defect-bounds.md) extend to exact **joint** frontiers for every translation subgroup. We retain exact Frobenius invariance throughout. In units of |H| physical pairs the answer is:

```
H=G:       (1,76), (7,22), (13,16), (19,10), (73,4).
H=C31:     (1,136), (7+6j,82−6j) for 0≤j≤12, (133,4).
H=C5:      (7,82), (13,28), (19,22), (25,16), (79,10).
H=trivial: (7,142), (13+6j,88−6j) for 0≤j≤12, (139,10).
```

Here each pair counts doubling and tripling arrow reversals in that order on the actual odd-order subgroup of order 155 in 11.a1 over F_(7³). Neither multiplication is being used on the even-order full point group. In particular the tripling minima alone are 620,124,50,10 in table order. The previous doubling minima are recovered exactly.

## Separate the midpoint sectors

Use records (midpoint mod H, signed half-difference) and the antisymmetry under reversing the difference. Every sector cut out by the supports in C5 and C31 is invariant under doubling, tripling and Frobenius. The midpoint zero sector is exactly the five-point frontier already computed; here only the conversion to physical pairs changes from 155 to |H|.

If some prime component has both nonzero midpoint and nonzero half-difference, orient the pair by a fixed antisymmetric choice on their ratio in that prime field. Choose the component deterministically from the support pattern if both work. Multiplication and Frobenius scale both numerator and denominator equally, so both defects are zero. These sectors can be optimized independently. The only nonzero-midpoint sectors left have disjoint supports, with the midpoint supported on one prime and the half-difference on the other.

## C5 midpoint and C31 difference: a linear frontier

After Frobenius the signed log coordinates lie in Z/4×Z/10, and reversing the difference adds (0,5). Doubling adds U=(1,4), and tripling adds V=(3,1)=(0,5)−U. The unsigned U-cycle has length twenty and a consistent lift (no multiple of U equals (0,5)). Consequently the two defect counts in orbit units sum to twenty, with the first coordinate any even number from zero to twenty: choose the positions of an even number of transitions around the cycle. Each orbit has size three under Frobenius. The normalized sector frontier is therefore (6j,60−6j) for 0≤j≤10.

## C31 midpoint and C5 difference: a single sharp corner

Use b∈Z/10 for the nonzero midpoint exponent modulo Frobenius; the C5 difference exponent is a mod4, with sign reversal adding 2. Doubling sends (a,b) to (a+1,b+4), tripling to (a+3,b+1). On unsigned a∈Z/2, each operation has two length-ten cycles and returns with reversed sign, so each needs at least two defects in orbit units. Both minima are attained at once. Here is a two-bit column certificate, with the low bit for a=0 and the high bit for a=1, in b order:
```
2,3,1,0,0,2,3,1,0,0 .
```
For a step with first increment j=1 or 3, the sign adjustment bit is floor((a+j)/2) mod2. Substitution shows the doubling defects exactly at (1,4),(1,9), and tripling exactly at (0,3),(0,8). Orbit size three makes the normalized frontier the single pair (6,6).

## Assemble without cancellation between sectors

If H contains C5, the C5 midpoint sector is absent; if H contains C31, the C31 midpoint sector is absent. Otherwise add its frontier to the zero-midpoint one. In the sum of the zero-midpoint frontier and the line (6j,60−6j), the three middle points fill consecutive x-values 7,13,…,79 along x+y=89. Only (1,136) and (133,4) from the outer lines stay nondominated. Adding (6,6) when allowed explains the remaining two rows. Independent signs on disjoint sectors give each claimed joint optimum.

The order inversion from Euler's one-operation result now extends to the whole Pareto comparison. Enlarging the subgroup removes different marked midpoint sectors; the loss is not controlled by subgroup cardinality. This is finite local point geometry, not a rational-rank criterion or a verification of the BSD preprint.
