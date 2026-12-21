# 27 and 125: what survives between the planar and solid rails

Start with the [archived planar Eisenstein C27](../05-knowledge/results/lagrange_collatz27_moore_eisenstein_unit_distance_hexagon_20261212.md), the [125-label affine panel](../05-knowledge/results/moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md), [Cauchy's order-125 Moore checksum](https://github.com/eliottcassidy2000/math/blob/79386957ef5601f30ff9fbcfce952df671b67837/research/cauchy-moore-five-adic-global-sum-and-port-checksum.md), and [Neményi's Pollock center census](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-pollock-prime-power-tetrahedral-move-threshold.md). The old Pollock paper proves the 2-versus-3 local degree by finite search. Below is a short explanation and the exact least active four-term target for the three-move center 125. Neither center solves the arbitrary-target Pollock problem.

## A cycle checksum versus an eigenlattice checksum

The alternating hexagon with sides 4,5 gives the induced Eisenstein unit-distance C27, diameter 13; a planar 120-degree rotation advances nine ticks. On the zero-sum integer lattice on C27, its Laplacian cokernel is cyclic of order 27, read by sum_i i x_i mod 27. Indeed the adjacent differences e_(i+1)−e_i generate the lattice, and consecutive differences become equal modulo the Laplacian columns. Their sum is zero, and the weighted moment sends each to 1 mod 27, proving the order. Changing the starting vertex leaves the read invariant on zero-sum input, while reversing orientation negates it.

If Moore-57 exists, the corresponding *deep* 125 checksum of the saturated eigenlattice quotient is instead the unweighted global sum mod 125; an additional mod-five port read sees the shallow seam. The 125-label affine panel is a different carrier, with additive group (Z/5)^3, not cyclic Z/125. Three five-valued coordinates do not by themselves give an order-125 element. Likewise C125 is another degree-two Moore cycle regardless of the deeper checksum in the degree-57 question. The planar and solid comparison is about which operator gives the read, not a numerical identification. No new Moore graph is assumed or constructed.

## Why center 27 cannot supply all three Pollock moves

Use half the marked coordinates A,B,C of the archived tetrahedral frame, writing a,b,c. If all three moves are integral, their pair products A B, A C, B C must be even. Since A+B+C is even, all three coordinates are even, so a,b,c are integers. The four shifted indices are m plus the even-sign combinations of a,b,c, and the move on c is c→−c−2ab/m. At an odd center m=p³, integrality in these half coordinates is exactly m|ab for that move (and cyclically for the others). Each magnitude is bounded by m−1, by averaging the two complementary positive companions. A zero coordinate makes at most one nontrivial neighboring class; equal magnitudes make two moves equivalent by a signed swap. Thus a three-neighbor vertex must have distinct nonzero magnitudes. None can be coprime to p, or both partners would be multiples of m. At least two magnitudes are multiples of p².

At m=27 the two high magnitudes are at least 9. If the product is negative, positivity requires the sum of all magnitudes ≤26, so the two high magnitudes both equal 9 and two moves coincide. If the product is positive, the move on the remaining coordinate creates a negative-product packet whose magnitude sum increases by at least 2·9·9/27=6. The original sum is at least 9+9+3=21, which makes the changed sum at least 27. Thus the third move cannot be positive in either case. The packet (9,9,−6) gives two distinct positive neighbors, so the maximum is exactly two.

## Exact minimum target with three moves at center 125

At m=125 the smallest possible distinct ordered pair of high magnitudes is (25,50). For a negative-product packet let x be the remaining magnitude and y,z the high magnitudes. The active tetrahedral total is
```
(4m³−4m)/6 + 2 I,      I = m(x²+y²+z²)−2xyz.
I = m(y²+z²)−(yz)²/m + m(x−yz/m)².
```
The base term is strictly increasing in each of y,z on 0<y,z<m. For any eligible high pair other than (25,50) it is at least its value at (25,75), already strictly above 381250. For (25,50) the optimum of the square is x=10, but this fixes its own Vieta move, so it is excluded. Nonzero x is a multiple of five. Its best remaining choices are x=5,15, giving I=381250. A positive-product packet cannot beat this, since even dropping its positive cubic term gives I≥125(5²+25²+50²)=393750.

Equality is attained by (a,b,c)=(50,25,−5). The shifted companion indices are (195,155,105,45). Moving the first, second, and third coordinates changes them to −48, −21, and −15 respectively, one at a time. All three moves are positive (even the absolute sums of the corresponding triples are below 124), integral, and distinct modulo the tetrahedral symmetries. Therefore the least active four-term total at this center with three distinct positive moves is **2,064,500**. A fixed fifth summand simply adds its own value.

## Fermat's two prime bases do not turn the cube into a single structure

Over the residue rings modulo 27 and 125, nonunit cubes are zero. On the units, the cyclic group orders are 18 and 100, so the cube map has image sizes 6 and 100 respectively. Thus the full cube-image sizes are 7 and 101. Over the fields F_27 and F_125 cubing instead permutes every element (it is Frobenius in F_27). More generally for a Fermat prime p≥5 cubing permutes the units modulo p³ since neither p nor p−1 is divisible by three. This explains a local residue contrast; it does not impose positivity of the integer moves or prove that the Fermat-prime list ends. In particular the 101 cube residues are not the rank-101 panel subspace, even though the old quinary panel has that same number.
