# Exact distinct-product counts at the square-shell boundaries

The [generic correlated-fault law](https://github.com/eliottcassidy2000/math/blob/ea8febea279f487be4403d313b1f5fa9cf90092f/research/collatz-merger-joint-precision-crop-and-correlated-fault-budget.md) excludes small windows around the bottom of each square-shell half. The exact formula there is equally simple.

Let R=ceil sqrt(m), D=R²−m, and let the crop radius be R+u for nonnegative integer u. Assume R>4(u+1)² and one wrap suffices at both orders, with low-bit precision high enough to distinguish whenever the smaller order wraps. Then the number of distinct distinguishing products is exactly
```
u(u+1) + 1 + min(u, floor(sqrt(D)))
+ [D≥R] · (1 + min(u, floor((sqrt(1+4(D−R))−1)/2))).
```
The last summand is defined as zero if D<R.

Write the two coordinates as R+u−i and R+u−j with i,j≥0, and keep only i≤j. If i+j≥2u+2, their sum is at most 2R−2, hence their product is at most (R−1)²<m. For i+j≤2u−1, the linear surplus above R² is at least R and dominates the quadratic offset, so all u(u+1) unordered pairs in these diagonals work. The remaining two diagonals yield the exact conditions:
- i+j=2u: put k=u−i, giving deficit k²; include iff k²≤D.
- i+j=2u+1: put k=u−i, giving deficit R+k(k+1); include iff k(k+1)≤D−R.

Distinct diagonals have distinct products because their linear terms differ by at least R, more than the total quadratic error; within a diagonal, the unordered pair is unique at each product. This proves the formula including shell boundary cases. For u=1 there are always at least three distinct qualifying products, even at D=0, while u=0 supplies at most two. Thus one wrong **product** report has exact radius R+1 throughout the family for all sufficiently large m, without a density qualifier. For larger fixed fault budgets the expression gives the least offset that supplies 2e+s+1 products.
