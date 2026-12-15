# Exact terminal top spill from one reciprocal sibling fiber, in every rank

The [terminal transpose theorem](https://github.com/eliottcassidy2000/math/blob/21fe5b5e77f594872c0de549ba7b1da76e5393a2/research/ramanujan_angular_transpose_terminal_mixed_digit_all_balanced_ranks.md) shows that a shallow leading word forces higher-digit top corrections. The [rank-two construction](https://github.com/eliottcassidy2000/math/blob/91b64b57be1cbd7812aed4f4ccadaed8b66d6697/research/ramanujan_angular_transpose_terminal_top_spill_exact.md) attains p−j corrections. Here is the exact count for its **one reciprocal sibling fiber** construction in every rank, without assuming different parent fibers decouple.

Let B=(Z/p^b)^R with b>=2, R>=2, and 1<=j<=p−2. At terminal relaxation h=(R−1)b, write y=N u in the normalized coordinates of the terminal theorem. Restrict u to the p^(R−1) top-depth children of **one fixed reciprocal parent** of depth b−1, with total mass a p-adic unit. The leading word is entirely on depth one and is a nonzero elementary angular column. Then the minimum number of nonzero top-depth marks in y under this restriction is
```text
p^((R−2)(b−1)) · ((p+1−j)p^(R−2)−1).
```
This is also the minimum number nonzero mod p^b on the top layer: the construction below gives exact zeros at the other marks. It is **not** a lower bound for lifts whose reciprocal input occupies multiple parents.

## A projective code with one removed point

Set m=R−1. At depth b, substituting the terminal matrix N shows that y is p^(b−1) times the transpose of the last-digit angular table applied to u. It vanishes unless the output parent is orthogonal to the fixed input parent mod p^(b−1). Identify the input children with an affine tangent space F_p^m. For every reduced output direction annihilating the fixed input direction, restriction of the pairing is a nonzero covector ℓ on this tangent. This is a bijection of projective directions with P^(m−1)(F_p), since restriction identifies the reduced input annihilator with its tangent dual. For each such ℓ there are exactly p^((m−1)(b−2)) orthogonal output parent lifts: in each of the b−2 lift digits the orthogonality equation cuts out one independent linear condition from m projective coordinates. Inside each such output parent, the pairing reads each value t∈F_p exactly p^(m−1) times, since the fixed reduced input vector gives a nonzero linear functional on the output tangent.

Modulo p, the nonzero top digit in these coordinates is
```text
F(t,ℓ) = sum_x (u_x mod p) (t+ℓ(x))^j,
```
a homogeneous degree-j polynomial in m+1 variables. In particular F(1,0) is the nonzero total mass. The pairs consisting of a projective ℓ direction and one value t, after choosing a representative of ℓ, run once through P^m(F_p) **except** [1:0:...:0]. Affine shifts from the chosen parent lifts merely permute the t-values, and unit scalars do not affect zeros. The [projective code distance](https://github.com/eliottcassidy2000/math/blob/21fe5b5e77f594872c0de549ba7b1da76e5393a2/research/ramanujan_angular_transpose_terminal_mixed_digit_all_balanced_ranks.md#elementary-distance-and-sharpness) in degree j is (p+1−j)p^(m−1). The deleted point is nonzero, so subtract one and multiply by the lift and tangent multiplicities. This gives the asserted lower bound already mod p^b.

## Exact zeros by concentrating the input along a line

Take an affine line in the input tangent, with direction v, and support u at j+1 distinct sites on it. Choose j distinct targets of the one-dimensional convolution with ω^j, prescribe exact zero there, and prescribe total input mass 1. The linear system over Z_p is invertible: modulo p, the translated j-th powers at the j+1 distinct input sites give a polynomial basis by Vandermonde, the sum fixes its leading coefficient, and evaluations at j distinct roots complete the conditions. The remaining p−j outputs are nonzero mod p, since the convolution polynomial is monic of degree j.

For any ℓ with ℓ(v) nonzero, its read is this same convolution up to an affine permutation of t and a Teichmüller unit. The j zeros are therefore **exact** on every such parent. For ℓ(v)=0, the read is a shifted ω^j(t) times the exact sum 1, giving a single exact zero. There are p^(m−1) projective ℓ with ℓ(v) nonzero, and (p^(m−1)−1)/(p−1) others. Hence the total of nonzero values in the unreplicated table is
```text
(p−j)p^(m−1) + (p−1)(p^(m−1)−1)/(p−1)
  = (p+1−j)p^(m−1)−1,
```
attaining the lower bound both as a residue count and as an exact support count. Geometrically the minimum polynomial is a pencil of hyperplanes that avoids the removed vertex, not a choice of j roots that can be optimized independently in each opposing direction.

For p=5,R=3,b=2 the optimal restricted spill counts at j=1,2,3 are **120, 95, 70**. At j=2, pricing all six opposing directions at the best local two-root value would predict 90, but the shared tangent loses one root in one direction (five extra real marks). Exhaustive discriminant checks in the two-dimensional tangent agree: the unreplicated minimum at j=2 is 19,41,109 for p=5,7,11, respectively. When R=2 the formula specializes to p−j, the known unrestricted optimum in that rank.

This result prices only further scalar coordinate changes of a specified construction; it does not identify an original Lean projective mark.
