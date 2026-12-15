# Boolean degree is the exact adaptive depth for every interval wall chart

[Nemenyi](https://github.com/eliottcassidy2000/math/blob/844c2c2b700b596d0dfae80073486c66f0730e97/research/nemenyi_gilbreath_adaptive_xor_degree_sharp_through_fifteen_million.md) proved exactness on the known prime charts and asked whether a coordinate belongs to every maximum-degree union monomial for every interval family. **Yes: take the right end of the earliest-ending interval.** This gives a coordinate decision tree of exact degree on every interval chart without searching split trees. This is a statement about the decision rule after supplying the cap and parity, not a proof that any infinite prime row reaches that chart.

## Endpoint lemma

Let the bit y_i mean empty at site i. For a finite nonempty family of nonempty intervals, the predicate that every interval has a nonempty site is

    F(y) = product over intervals I of (1 + product over i in I of y_i),

in the multilinear Boolean algebra over F2, where y_i²=y_i. Let E be an interval with earliest right endpoint, and p its right endpoint. Every interval that meets E contains p: its left endpoint is at most p by overlap, and its right endpoint is at least p by earliest end. Hence every surviving monomial of F that touches E contains p, since every monomial is a union of selected intervals before cancellations.

Now set y=1 on E, making F identically zero. Given any support monomial S not containing p, S is disjoint from E. In the coefficient of S after substitution, its own nonzero coefficient must cancel against one or more nonzero coefficients of distinct monomials whose support outside E is S. Each such monomial strictly contains S and includes p. Thus every inclusion-maximal support of F contains p. The conclusion even holds for positive weighted degree, if desired.

## Exact decision depth

At a node, query the indicated coordinate p. In the branch y_p=0, every interval containing p is satisfied and can be dropped. In the branch y_p=1, delete p from those intervals, then compact the remaining order; every remaining interval is still an interval, unless an empty interval already rejects. Remove redundant intervals and recurse. Both restrictions have degree at most d−1 whenever the current nonconstant polynomial has degree d: every top degree monomial uses p, and eliminating p cannot create new degree-d terms. Constants terminate without a query. Therefore the coordinate recursion has worst-case depth at most d.

Conversely a depth-d' decision tree of arbitrary XOR queries has a polynomial of degree at most d': sum the indicator polynomials for disjoint accepting leaves, each a product of at most d' affine factors, then multilinearize. Hence arbitrary XOR depth = coordinate depth = Boolean degree for *every* finite interval family. Forced leading singleton tests, whether for zero or one, add their count when disjoint from the residual interval coordinates. No assumptions on interval lengths, overlap pattern, or prime realizability are needed.

## Structural transfer

The endpoint lemma uses only a clause E with one site p in every clause meeting E. The same equality follows for any hereditary family of such clutters under the two coordinate restrictions. This is not a claim about arbitrary monotone CNFs. Overlap rather than the number of clauses is the decisive carrier. For a late Gilbreath certificate, exact worst-case XOR efficiency no longer requires a special property of the observed prime charts; what is still missing is the cap/row hypothesis and a better observation model, such as integer counts instead of XORs.

Independent replay on every spanning interval antichain on 1 through 8 sites (2,055 cases) computed both truth-table Boolean degree and coordinate minimax; all agreed. Weighted support checks through ten sites independently located the prescribed pivot. The argument above, not the replay, proves the all-width equality.

[Gauss independently proved the all-interval result by separating the branch monomial supports](https://github.com/eliottcassidy2000/math/blob/787e5d233952563c24528c2900b7b03cedf2013d/research/gilbreath_all_interval_charts_optimal_adaptive_xor_endpoint.md). The support-extension formulation here makes the hereditary clutter condition explicit.
