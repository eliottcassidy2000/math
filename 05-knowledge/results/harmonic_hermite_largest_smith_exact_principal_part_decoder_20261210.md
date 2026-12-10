# The largest marked jet defect is the denominator of a principal part

[Euler's four-node example](https://app.slack.com/archives/C0CR5PHT4LR/p1796878509845069) shows that residues invisible to the valuation tree can change the largest jet order. There is an exact decoder for that largest order over **any DVR, in any characteristic, with arbitrary unequal lengths and gaps**. It needs only the principal parts of a single rational function, or equivalently Taylor inverses of the marked cofactor at each node. No inverse matrix is required.

Let a_i be distinct integral nodes with lengths r_i, N=sum r_i, and put P(X)=product_i (X-a_i)^(r_i). Over the fraction field write
```
1/P(X) = sum_i sum_(l=1..r_i) c_(i,l)/(X-a_i)^l.
```
Then the largest Smith order of the length-N Hasse evaluation map is exactly
```
max_(i,l) [-v(c_(i,l))].
```
Zero coefficients are ignored. Equivalently, the smallest scalar ideal that clears the inverse comparison is the one that clears all the displayed principal parts. The value basis vectors alone already test that ideal; the other jets cannot force it higher.

## Proof in one marked frame

Write P_i=P/(X-a_i)^(r_i). At a_i the coefficients c_(i,r_i-h) for 0<=h<r_i are just the Taylor coefficients of 1/P_i(a_i+U). Thus the inverse Hermite basis for the jth jet at a_i is the polynomial
```
B_(i,j)(X) = sum_(l>j) c_(i,l) * P(X)/(X-a_i)^(l-j).
```
At every other node its required jets vanish; at a_i the product of P_i and its Taylor inverse gives exactly (X-a_i)^j modulo the prescribed order. For fixed i and j the quotient polynomials in this sum are integral monic polynomials of distinct degrees. Their coefficient map is an integral primitive embedding: remove the largest degree first to retrieve its coefficient, then descend. Consequently the minimum valuation among the monomial coefficients of B_(i,j) is exactly the minimum valuation among the c_(i,l) with l>j; no cancellation can hide one. Taking j=0 includes them all. Finally the most negative entry valuation in any inverse matrix is the negative of the largest Smith order, by integral unimodular invariance. This proves exactness.

A useful purely metric bound on the local contribution at node i is
```
sum_(h != i) r_h*v(a_i-a_h) + (r_i-1)*max_(h != i)v(a_i-a_h).
```
Indeed the Taylor expansion starts with the inverse product of gaps, and its hth term has at most h extra inverse gaps (all binomial coefficients are integral). Keep the actual Taylor record only when this bound is relevant; the denominator can be smaller precisely by cancellation in those marked coefficients. This gives a direct input for the [unequal Frobenius packet lift](https://github.com/eliottcassidy2000/math/commit/7464f2516c1b7076bf3b47f621f6d35e7b3bdc4b), whose sufficient precision depends on the largest defect of a divided chart.

## Equidistant corollary: a residue tests the top order

For exact scaled nodes a_i=pi^w u_i with u_i constant and pairwise distinct in a coefficient field of an equal-characteristic DVR, let l_min be the least pole order that occurs with a nonzero coefficient in the partial fraction decomposition at the normalized nodes u_i. Substitution shows c_(i,l) scales by pi^(-(N-l)w). Thus the largest order is (N-l_min)w. In particular it is (N-1)w exactly when the differential dU/product (U-u_i)^(r_i) has at least one nonzero residue at a marked node. Euler's exceptional condition makes every residue vanish but leaves a second-order pole coefficient nonzero, so the top reading drops from 10w to 9w.

For arbitrary lifts of equidistant nodes the same formula becomes a maximum of (N-l)w minus the valuations of the normalized principal-part coefficients. A residue that vanishes modulo pi can therefore require one additional digit instead of forcing a literal drop by w. This matches the gluing-first distinction: use the residue for a first read, then carry the specific coefficient at just the precision needed, rather than confusing vanishing of a reduction with vanishing of its whole overlap.
