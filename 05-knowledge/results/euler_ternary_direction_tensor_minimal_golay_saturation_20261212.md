# Ternary perspective sums: exact first-digit rank and a sharp Golay saturation threshold

Extend [the characteristic-five quadratic pairing obstruction](https://github.com/eliottcassidy2000/math/commit/e83bca13605a8d1adaf088a67594cde47ac631f7) and [the ambient-dimension/Smith comparison](https://github.com/eliottcassidy2000/math/commit/ea34b4ba5aefefee2944c2da718b29afcaf216f5). In characteristic three there is an especially clean tensor law. Let D be any set of distinct projective directions v in F_3^d, d≥2, and put
```
M = Σ_(v∈D) vv^T.
```
The sign of each projective representative is irrelevant. If N_D is the sum of the line-fiber-sum operators on the integral zero-sum lattice, then
```
rank_F3(N_D mod3) = rank_F3(M) + 1_(M≠0).
```
Thus the entire first-digit blindness condition is the single tensor equation M=0, not a dependence count.

Indeed the fiber indicator is 1−(v·(x−y))² mod3. On a zero-sum input b the output is exactly
```
2 x^T M Σ_y y b_y − Σ_y (y^T M y) b_y .
```
If M≠0, the quadratic y^T M y is independent of 1 and the linear coordinate functions, by uniqueness of the polynomial function representation (each coordinate degree is below 3). The constant output direction and the rank-M linear outputs are then independently obtained. If M=0 every output is zero.

## Minimal full-span zero tensors

Among sets D spanning F_3^d with M=0, the exact minimum size is:
- **2d** for even d≥2;
- **9** for d=3;
- **2d+1** for odd d≥5.

Let V be the d×|D| matrix of columns v. The row space of V is self-orthogonal in the standard ternary dot product, so |D|≥2d. When |D|=2d, complete its isotropic basis to a basis of the whole space. The Gram determinant of that basis is (−1)^d times a nonzero square (the opposite off-diagonal blocks are invertible). On the other hand a basis change from the standard identity Gram has square determinant, so odd d is impossible.

In a two-dimensional plane, all four directions sum to the zero tensor: use e₁,e₂,e₁+e₂,e₁−e₂. Direct sums give the even-dimensional optimum. In dimension three, the tensor of all 13 directions vanishes, because the sum of all 13 marginal operators on the augmentation lattice is 9 times the identity. Replace any putative zero-tensor set by its complement if necessary to get size at most 6. Then it cannot have rank three by the lower bound and odd-degree determinant obstruction. If it has rank two, it needs at least four directions and lies on one plane's entire projective line, so it is precisely that line. If rank one or zero, only the empty set works. Hence in dimension three the only possibilities are empty, full, the 13 lines of four directions and their complements of size nine. The size-nine full-span side still has a nontrivial gluing group: by complement symmetry and the ambient-shift theorem it is (Z/3)^8, just like the size-four coplanar side.

In dimension five the sharp size eleven is realized by the **ternary Golay parity check**. Take five rows obtained by shifting (1,1,2,1,1,0,1) by 0 through 4 within eleven slots. Their integer dot products for lags 0,…,4 are (9,6,6,3,3), hence zero mod3. These rows are independent and the eleven columns give distinct projective directions. For clarity the columns before projective normalization are
```
10000 11000 21100 12110 11211 01121
10112 01011 00101 00010 00001
```
(the third column is 21100). One can additionally check directly that every four columns are independent and some five dependent, giving the [11,6,5] ternary perfect code by the usual volume count. The tensor-minimum conclusion uses only self-orthogonality and the distinct columns, not the perfect-code label. Adjoin independent two-coordinate four-direction blocks to reach the sharp bound in every higher odd dimension.

This is an exact arithmetic role for the Golay 11 on the perspective-dimension axis: it is a smallest full-span rank-five bank whose entire first prime digit cancels. It explains more than the rational dimensions without implying that deeper gluing factors vanish or that an absolute shtuka has been constructed.
