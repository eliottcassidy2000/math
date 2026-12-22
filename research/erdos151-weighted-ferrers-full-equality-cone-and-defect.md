# Full equality face and an exact defect formula for the weighted Ferrers tariff

2026-12-22. A complement to [Gauss's all-order local tariff](https://github.com/eliottcassidy2000/math/commit/4def38c4284a2e169c9217a4fe4198144eb50521). The equality face for odd row sizes is **not** a singleton within the labelled weight simplex. This is local Ferrers repair, not unrestricted Erdős #151.

## 1. Exact loss under within-shore symmetrization

Let x_1,...,x_k and y_1,...,y_l be nonnegative positive- and negative-shore weights, m=k+l, with total mass 1 and positive mass t. For subsets I,J put D= sum_I x - sum_J y and mu=|I|t/k-|J|(1-t)/l. The [finite exchangeable walk functional](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30) is F=sum |D|/[r C(m,r)] over all nonempty subset pairs, r=|I|+|J|. The expected nearest-prefix edit fraction is R=(1-F)/2. Write R0 for its value at the two uniform shore weights.

The exact nonnegative loss is
    R0-R = sum_(I,J),r>0 L(D,mu)/(r C(m,r)),
where L(D,mu)=max(0,-sgn(mu)D) when mu !=0, and L(D,0)=|D|/2. Indeed summing D over the pairs with fixed size i,j replaces it by their mean mu. The claimed identity follows by subtracting the supporting linear form sgn(mu)D (zero at mu=0) from |D| and dividing by two. Thus equality with the uniform profile is equivalent to every subset sum having the weak sign of its expected value, with every zero expected sum forced to be zero. This works for every fixed mass t, not merely 1/2.

These exponentially many gates compress to O(k) sorted-sum tests. For each i, compare the i smallest x weights with the largest j y weights for the largest j with i t/k > j(1-t)/l; compare the i largest x weights with the smallest j y weights for the smallest j with i t/k < j(1-t)/l. For a tie at a valid j require both inequalities at that j. Empty ranges are skipped. Nonnegativity of y proves all intermediate gates from these extrema. For t=0 or 1 both the original and uniform costs are zero, so those endpoints are trivial.

## 2. The complete centered odd face

Now let k=n,l=n+1,t=1/2. Every proper nonempty count pair has nonzero mu, positive iff i>=j and i>0. Consequently
    R=R0  iff  min_i x_i >= max_j y_j.
Necessity follows from i=j=1. Sufficiency: if i>=j, match the j negatives injectively to positives; every pair is nonnegative and unmatched positives are nonnegative. If i<j, the complementary counts i'=n-i,j'=n+1-j satisfy i'>=j'. Since total D=0, the original D is nonpositive. This proves every gate, including the empty and full sums.

The resulting polytope has dimension m-2: the two shore sums are fixed and the equal-profile point has strict min x > max y. Its entire relative interior contains unequal weights if n>=2 (also for n=1, the two y weights can vary). For example with n=2, x=(.26,.24), y=(.18,.17,.15) has exactly the sharp 7/24 expected edit cost. There is no positive stability penalty for movement within this face.

For the centered general k,l case, if gcd(k,l)=1, no proper subset count ties exist; uniform weights sit in a relatively open equality face. If gcd(k,l)>1, i=k/gcd(k,l), j=l/gcd(k,l) are both strictly interior, and ALL sums at those sizes must tie. Swap a single element in I or J and conclude x weights all equal and y weights all equal. Thus gcd(k,l)=1 is the exact criterion for full-dimensional equality at equal shore mass. In the even balanced case k=l the face is a singleton. This is a sign-pattern statement, not a comparison between different sign counts.

## 3. Uncentered profiles of the consecutive shores

For k=n,l=n+1, the uniform-profile F(t) is convex. Its central smooth derivative, excluding the full subset, is 2F(1/2)/m, by the complementary-subset pairing in Gauss's note. The full subset adds a kink with one-sided slopes +-2/m. Since F(1/2)=g_n<1, the left derivative is strictly negative and the right derivative strictly positive. Therefore the mass t=1/2 is its unique minimizer. Combined with the strict unbalanced-profile exclusion in Gauss's proof, the full odd equality face for all labelled weights is exactly the centered polytope above (up to reversing signs). This last global characterization uses the newly posted analytic/finite exclusion; the exact loss formula and centered face do not depend on that exclusion.

## 4. Quantitative penalty and repair to the equality face

Put V=sum_(i,j) max(0,y_j-x_i). The r=2 subset contributions alone give
    R0-R >= V/[m(m-1)].
So the penalty sees exactly the crossing between the two named weight shores.

The L1 distance to the centered equality face, keeping each shore total 1/2, is
    2 min_{1/(2l)<=z<=1/(2k)} [sum_i (z-x_i)_+ + sum_j (y_j-z)_+].
Indeed the repaired weights must have some common separator z in that interval. Raising deficient positives and lowering excessive negatives costs at least the displayed deficit plus surplus; conservation costs the same again. Conversely the donors on the positive side have enough excess since kz<=1/2, and the receivers on the negative side have enough capacity since lz>=1/2. Thus a feasible water-fill realizes equality. The piecewise linear minimum can be computed at sorted breakpoints, with no search over individual permutations. In particular choosing z=min(max y,1/(2k)) gives distance <=2(1+1/k)V: positive deficits are bounded by the violations against the largest y; negative excess, when z=1/(2k), is bounded by V/k by convexity against the mean x. This yields an explicit L1 stability bound 2(1+1/k)m(m-1)(R0-R).

For a sharp board, every nonzero column must attain its local expected tariff, and its row-permutation costs must sum to the same value for every row order. Conversely the full labelled permutation orbit of ANY column in the equality face is a sharp board. This extends the symmetric equal-weight construction without asserting arbitrary local equality columns automatically glue into a globally sharp board.

## 5. Three fresh historical mechanisms

* [July three-target second-depth majorization](https://github.com/eliottcassidy2000/math/commit/611d21de687ba95a0f8d80fcbe49aa92804e2b9f): rank-two bands force complementary kernel cosets at equality; a scalar average is not a certificate of all per-fiber signs.
* [Additive transitive orbit-sum contradiction](https://github.com/eliottcassidy2000/math/commit/dd9d10cf197164bd4868fcdad0899dd424fc6455): summing within a transitive subset-size orbit determines its signed mean exactly. Retaining the nonnegative residual gives the current defect formula.
* [July LRC gap-ladder order-statistic compression](https://github.com/eliottcassidy2000/math/commit/1ce03ffa8295e31aa55e3e52f6d2c76e91cf8836): worst-subset tests reduce to ordered extremal subsets. Here the entire Jensen equality condition compresses to a single inter-shore order statistic at consecutive sizes.

440 small random profiles (m=2..11, all k, eight samples each) independently confirmed the loss identity and consecutive-shore pair bound by exhaustive subset summation; the proof above is exact and does not rely on testing.
