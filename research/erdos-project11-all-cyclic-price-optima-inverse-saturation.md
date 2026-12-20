# Cyclic cactus price optima at every size by inverse saturation

For every m>=2, the sharp common/separate ratio of a circulant normalized price matrix with global cross-ratio cap K is
```text
(1/m) sum_(j=0)^(m−1) K^(j/m).
```
This allows arbitrary weights on its rows. The upper bound also holds for every translation-invariant matrix indexed by a finite group of order m, not necessarily abelian. Attainment for the noncyclic groups is not asserted. Together these results extend [the cyclic checks through eight names](https://github.com/eliottcassidy2000/math/blob/888a02cae3f057cc5a3cf212c5d0650791b094ef/research/project11-cyclic-price-majorization-five-through-eight.md) using [the balanced log face](https://github.com/eliottcassidy2000/abstract-structures/blob/fff604a82a886ff153e42b5a9546c9842420cccb/abstract-concepts/cactus-price-majorization-balanced-log-face.md).

## Saturation never violates a triangle

Assume K>1, and write the normalized log matrix as a(i^{-1}j), with a(1)=0 and a>=0. Put f(g)=max_x(a(gx)−a(x)). The cross-ratio bound says f(g)+f(g^{-1})<=1. Also f>=a, f(1)=0, and f(gh)<=f(g)+f(h), directly by splitting the difference at hx.

Complete every inverse pair to sum one by defining
```text
b(1)=0,   b(g)=[1+f(g)−f(g^{-1})]/2 (g≠1).
```
Then b>=f pointwise. For g,h,gh all nonidentity, write
```text
2(b(g)+b(h)−b(gh))
 = 1 + [f(g)+f(h)−f(gh)]
     − [f(h^{-1})+f(g^{-1})−f(h^{-1}g^{-1})].
```
The first bracket is nonnegative. In the second use f(g^{-1})<=f(h)+f(h^{-1}g^{-1}) to bound the whole bracket by f(h)+f(h^{-1})<=1. Thus b is subadditive. If either input is the identity the triangle is equality; if their product is the identity the left side of the unscaled triangle sum is one. This proof never changes the order of group multiplication. Subadditivity then puts any row difference of B_ij=b(i^{-1}j) in an interval of width at most b(g)+b(g^{-1})=1.

## Applying the balanced face

B has equal row and column sums by translation, with B_ij+B_ji=1 for distinct names and diagonal zero. The balanced-face triangle sum therefore majorizes each row by 0,1/m,...,(m−1)/m. Briefly center off-diagonal entries at 1/2; the centered matrix is skew and has zero row sums. Each centered triangle sum has magnitude at most 1/2 by the two directed triangle inequalities for B. Summing those triangles across a k-element set in the row bounds its k largest centered entries by k(m−1−k)/(2m). The full row sum is fixed. The conclusion applies by convexity to K^B, and then to the original matrix by entrywise domination. The smallest weighted column is at most the average weighted column, which is bounded by the displayed grid mean for every row weighting.

On the cyclic group choose b(g)=(g mod m)/m. Translation differences have width at most one, and uniform row weights give the grid mean in every column. This proves sharpness at all finite cyclic sizes and the logarithmic-mean limit as m grows. No optimality is claimed for nontranslation-invariant compressed price schedules, nor does this imply integral descent.
