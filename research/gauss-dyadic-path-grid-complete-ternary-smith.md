# Complete ternary Smith spectrum of a merged dyadic path rectangle

This complements [Neményi's full distance-regular spectrum](./moonshine-distance-regular-corner-clock-complete-smith-spectrum.md) and [Euclid's dyadic mod-2 rectangles](https://github.com/eliottcassidy2000/abstract-structures/blob/3c6d190c641e4a7dec926ca14a91aada81254e3d/abstract-concepts/moonshine-separate-axes-and-diagonal-moment-collapse.md). Path rectangles of these sizes need not be distance-regular. Use the corner of the Cartesian product, with one merged adjacency transfer. The [path and Cartesian eigenvalue formulas](https://aeb.win.tue.nl/2WF02/spectra.pdf) reduce the problem to an integral interpolation at clusters of eigenvalues.

Let the path sizes be 2^a−1 and 2^b−1, 2≤a≤b, with d=2^(a−1)−1 and e=2^(b−1)−1. Then the exact rational Hankel rank is
```
R = 1 + 2d + 2d² + 2(e−d)(1+2d).
```
For a Hankel block of size at least R, the full ternary valuations of the R nonzero Smith factors are
```
0 repeated R−2d−1 times;  1 once;  2 repeated 2d times.
```
There are no higher nonzero ternary valuations. For primes p≥5 congruent to ±3 mod 8, all R factors are p-adic units. This latter assertion is not a classification of all odd primes.

## Shared and unshared spectral coordinates

Put M=2^b, m=2^a and ζ a primitive 2Mth root. The positive eigenvalues of the larger path are λ_j=ζ^j+ζ^(−j), j=1,…,e. Together with 1 they are a basis over Q of the real cyclotomic subfield: λ_j is a monic integral polynomial of degree j in λ_1, which has degree M/2=e+1. The smaller axis has precisely the shared positive eigenvalues with j a multiple of M/m, and there are d of them. Both axes also have the negatives and zero.

Consequently all the sum eigenvalues can be indexed by coefficient vectors in the signed coordinate basis. A vector supported only on the shared coordinates can have ℓ¹ norm at most two, giving 1+2d+2d² possibilities. One unshared ±λ_j uses up the larger axis; it can be paired with zero or one of the 2d shared signed coordinates of the smaller axis. These options give the remaining 2(e−d)(1+2d). Every such eigenvalue has positive corner weight over the reals, hence contributes to rational Hankel rank.

## Modulo three, the only collisions are known two-point clusters

Work in the unramified p-adic extension containing the 2Mth roots of unity. At p≡±3 mod 8 the class of p generates the units modulo 2M up to sign. Indeed v₂(p²−1)=3, and for j≥1 successive squaring gives v₂(p^(2^j)−1)=j+2; the powers with even exponent are 1 mod 8 and cannot be −1 at a higher modulus. Thus the reduction of λ_1 has degree e+1 by its Frobenius orbit, and the coordinates remain linearly independent modulo p. At p≥5 no two distinct coefficient vectors collide. At p=3 only the vectors +2 λ_j and −λ_j, and the two with opposite signs, collide, each for one shared j. Their actual separation is 3 times a unit: λ_j≠0 in the residue field when 0<j<M/2.

The large-axis corner weight is
```
w_j = (2 − ζ^(2j) − ζ^(−2j))/(2M),  and w_0=2/M for the zero eigenvalue.
```
Each single-axis weight is a unit at every odd prime, and the smaller-axis weights on shared eigenvalues (including zero) are c=M/m times the corresponding large-axis weights. Thus every nonzero singleton or collided node has unit weight individually: if a nonzero sum has more than one ordered representation, the multiplicity is exactly two and its product weights agree. The zero sum has weight
```
(m/M) · Σ_(small axis weights u) u² = 3/(2M),
```
by the fourth-power sine sum on the m−1-site path (m≥4). This is the only single-node factor of ternary valuation one. For each two-node cluster the sum of its weights is c w_j(w_j+2w_0). Modulo three the parenthesis reduces to w_j−w_0, which is nonzero since, up to a unit, it is (1+ζ^(2j))(1+ζ^(−2j)), and j is not M/2.

## Read the full local Hankel form

The weighted-evaluation Gram form on polynomials of degree <R is the corner Hankel form. The monic polynomials of distinct residue clusters have pairwise unit resultant, so the Chinese remainder decomposition is an integral basis change over the unramified extension. A singleton gives its weight. For a double cluster, the local basis 1,x−λ uses one cluster node λ. The top-left pivot is the unit sum of weights, while the determinant is the product of weights times the square of node separation. Its valuations are therefore (0,2). Extension to an unramified ring preserves the integer Smith valuations. Larger truncations add only zero factors because the monic polynomial of all the sum eigenvalues annihilates the moment sequence.

Direct corner walks mod 27 and modular Smith elimination checked (3,3), (3,7), (3,15), (7,7), (7,15), (15,15), (15,31), and (31,31). For 3×7 the ranks at moduli 2 and 3 are respectively 7 and 14 and the rational rank is 17; exactly one factor first appears at 3 and two more at 9 in the 3-adic filtration. For 7×7 the ternary multiplicities are (18,1,6), in contrast to binary rank one and rational rank 25.
