# An aggregate Bernoulli law need not survive named-edge tilts

Start with [the private-page matching distribution](https://github.com/eliottcassidy2000/abstract-structures/blob/d8faccd4fdd115adf551440fb29341e174f74f63/abstract-concepts/moonshine-private-page-matching-polynomial-frontier-counts.md). Each spine vertex independently chooses one incident edge, with all choices having positive probability. Let I_e indicate that both endpoints chose e, and let w_e be its probability. The total of the indicators has the known Poisson–binomial law. The named indicators behave differently: their *multivariate* probability polynomial is real stable exactly when every spine component with an edge is a star or a triangle. Moreover under a weak common positive tilt the sign of the first nonzero covariance is determined by the parity of the distance in the line graph.

## An exact three-edge test

Write z_e for the activity of indicator I_e. The joint probability polynomial is the independent-set polynomial of the line graph evaluated at x_e=w_e(z_e−1). If there are three spine edges a,b,c in a simple path, specialize every other z to 1. The resulting polynomial is
```
F = (1+w_a(z_a−1))(1+w_c(z_c−1)) + w_b(z_b−1).
```
Fix any real z_b>1. Under the probability law tilted by z_b^{I_b}, the two end indicators have covariance
```
w_a w_b w_c (z_b−1) / (1+w_b(z_b−1))² > 0.
```
In fact both single-event probabilities and their joint probability are divided by the same normalizer, since I_b=1 forbids either end event. Without the tilt, the disjoint ends are independent.

The same identity directly disproves real stability, which means nonvanishing when every activity has positive imaginary part. Pick z_a in the upper half-plane. Solving F=0 for z_c yields an upper-half-plane value: the negative real number −w_b(z_b−1) divided by 1+w_a(z_a−1) has positive imaginary part. Now move all fixed real activities, including z_b and the discarded activities at 1, slightly into the upper half-plane. The root in z_c stays there by continuity of the quotient, whose denominator was nonzero. Conversely, a connected simple graph without a three-edge simple path is a star or a triangle (extend a two-edge path; a triangle cannot have an adjacent extra vertex). In either component every pair of edges meets, so its probability polynomial is a nonnegative affine linear form in the activities, nonzero on the upper half-plane. Components factor.

## Distance law for a weak common tilt

Let a,c be separate edge names, with distance d in the line graph L and 0<d<infinity. Set every activity to 1+t for small t>0. With the probability of a placement multiplied by (1+t) to the power of its number of mutual pages, the covariance satisfies
```
Cov_t(I_a,I_c)
 = (-1)^d t^(d-1) SUM_{shortest a→c paths Q in L} PROD_{e in Q} w_e + O(t^d).
```
If the two edge names lie in distinct line-graph components, the covariance is identically zero.

To verify the expansion, take the formal logarithm of the independent-set polynomial in x. A monomial's support can contribute only if it induces a connected subgraph: specialize all other x's to zero, factor across components, and take the logarithm. For squarefree support S the coefficient is the sum of (−1)^{number of edges} over connected spanning subgraphs of L[S]. One proof works modulo all x_e²: expand independence by inclusion–exclusion over the present incompatible pairs inside each S, so that the weight of each spanning subgraph factors over its connected components. The independent-set series is then the exponential of the connected-subgraph series in that squarefree ring (the factorial removes the ordering of the components). Taking logarithms proves the coefficient identity. The lowest total degree containing both a,c is therefore d+1. Such a monomial is squarefree and its support consists of the vertices of one shortest path, with no chord. Its coefficient is (−1)^d, since the path has only one connected spanning subgraph. Finally the named covariance for a≠c is z_a z_c times the mixed activity derivative of the log probability polynomial. Substituting x_e=w_e t lowers the order by two and gives the displayed formula.

Thus the first observable correlation after a small common tilt is positive at distance two, negative at distance three, and so on. The shared count law does not recover these named signs; this is a distinction between aggregate and marked reads, not a bound on an Erdős conjecture.
