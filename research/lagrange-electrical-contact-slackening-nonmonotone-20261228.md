# A sole bad ellipsoid contact can create another, but the failure is local

Use the reciprocal-radius John ellipsoid on the sum-zero space, exactly as in the [single-removal test](https://github.com/eliottcassidy2000/each-problem/commit/e5958358d6330485814816c46321e246a17f8141). A positive entry of the inverse covariance off the diagonal is a negative contact conductance. Assume the all-tight covariance is positive definite and its only positive off-diagonal is c=K_ij>0. Write a=K_ii, b=K_jj and D=ab−c².

**Incident-only certificate.** After optimizing the one slack on ij, it is enough to check the updated contacts incident to i or j. No other check can fail unless at least two other vertices each acquire a bad incident contact to the *same* side of the removed pair. Thus the full inverse-matrix scan in the one-defect case reduces to a linear-size sign test. Nonetheless, monotonicity fails even in dimension three and with all initial good contacts strict.

## Sign localization

For a vertex v distinct from i,j, define x_v=−K_iv and y_v=−K_jv, both nonnegative. The optimal rank-two update from the cited test gives

    K'_iv = −R_v,     R_v = x_v−(c/b)y_v,
    K'_jv = −S_v,     S_v = y_v−(c/a)x_v,
    K'_vw−K_vw = −(c/D)(x_w S_v+y_w R_v).

For example these identities follow by applying Woodbury and observing that the ij principal block of K' is diag(D/b,D/a). If either outside endpoint, say v, has R_v,S_v≥0, its disjoint-edge correction is nonpositive. If v acquires a bad i-contact and w a bad j-contact, then R_v<0, S_v>0 and x_w>(a/c)y_w. Therefore
x_w S_v+y_w R_v≥y_w[(a/c)S_v+R_v]=y_w(a/c−c/b)y_v≥0, again ruling out an increase. The same reasoning with i and j exchanged handles the opposite assignment. A vertex cannot acquire both signs because c²<ab. Any new bad edge disjoint from ij must thus join two vertices acquiring bad contacts to the same side. In particular, if all R_v,S_v≥0, the one-pair candidate obeys every KKT sign and is the unique global optimum.

## An open four-radius counterexample

Take (r1,r2,r3,r4)=(1,1/2,t,1/6) with 7/30<t<1/4. In coordinates dual to Pe1,Pe2,Pe3 the all-tight covariance has matrix

    H = [[49/36, −2/9, h],
         [−2/9,   4/9, e],
         [h,       e,  (t+1/6)²]],
    h=7/36−5t/6 ∈ (−1/72,0),   e=1/9−t/3 ∈ (1/36,1/30).

Indeed H_ij is one half of d_i4²+d_j4²−d_ij² for i≠j. The matrix is strictly diagonally dominant and positive definite. The upper 3×3 principal block of K is H^{-1}. Its off-diagonal cofactor numerators on (12,13,23) are h e+(2/9)(t+1/6)²>0, (4t−1)/9<0, and −(2/9)h−(49/36)e<0, respectively. Also K_i4 is minus the row sum of H^{-1}. All three row sums are positive: for the first use the positive diagonal cofactor ≥(4/9)(4/25)−(1/30)² and negative cofactor 13 of magnitude <1/135; for the second use the positive diagonal cofactor ≥(49/36)(4/25)−(1/72)² and magnitude of cofactor 23 at most 49/1080; for the third the positive diagonal cofactor is 5/9, dominating both negative cofactors. Thus exactly one conductance is negative, with every other one strictly positive.

Removing (1,2) replaces H12 by zero. The cofactor for K'13 is then −(4/9)h>0: a previously strict good contact becomes bad. Removing both (1,2),(1,3) instead sets H12=H13=0. The remaining positive definite block on {2,3} has e>0 and both diagonal entries greater than e, so its inverse has negative off-diagonal and positive row sums. This certifies the full optimum with exactly those two slack contacts. The squared reductions are 4/9 and 5t/3−7/18. Taking t=6/25 and scaling the speeds by 6 gives the distinct integer speed example (6,12,25,36); scaling does not change the active set. This is not an all-speed Lonely Runner result.

The [earlier AP active sets](https://github.com/eliottcassidy2000/math/commit/cf9390246ef1c119cbd9e2fe583dbd44cba313c7) give the complementary case where a second bad contact was already present. Archive perspectives: [rhombic covering optimization](https://github.com/eliottcassidy2000/math/commit/1ad66d3662d542cf186220f3eb5be5fdbad944e9) separates a geometric optimum from a convenient candidate; [named unit contacts](https://github.com/eliottcassidy2000/math/commit/8c511fdf69bfad3c2d222582dfd209d78ef18687) keep the individual contacts instead of an aggregate; [margin-window bridge](https://github.com/eliottcassidy2000/math/commit/04119211eb8728ea31b84934b504dc7bed225e6e) is a distinct instance where an open margin gives a genuine interval rather than an equality-only example.
