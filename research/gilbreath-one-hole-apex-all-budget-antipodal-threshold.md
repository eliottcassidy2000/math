# One missing Pascal cell: the exact all-budget threshold

The [one-hole deficit result](https://github.com/eliottcassidy2000/math/blob/29ec8c3b6d8b8cecf370715fd56ca0c38c987e61/research/gilbreath-pascal-apex-product-rigidity-and-one-hole.md) fixes the minimum *sum* of the two supports at width 2^m−1. With a fixed coefficient budget k, the output sometimes does improve by one. Its first possible improvement in each dyadic tier is exactly the last budget of that tier.

Work over F₂. Write N=2^m, d=2^r with d≤k<2d and 1≤k≤N−1. On the first N−1 masks, an apex-one polynomial with at most k coefficients has minimum output weight N/d, except that it is N/d−1 at k=2d−1 (including d=1). For m≥1 these cases cover every allowed budget.

## Antipodal lemma on the full cube

If f(0)=f(1^m)=1 and its full output support is exactly 2^j, j≥1, then its polynomial has at least 2^(m−j+1)−1 coefficients. This is sharp. Use the [dyadic full-cube staircase](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md), which states that k<2^h forces output weight at least 2^(m−h+1) for an apex-one polynomial.

Induct in m; j=m is immediate. Set d=2^(m−j)>1 and split f into the two half-cube outputs A and B=A+G. Let a,g be the coefficient counts for A,G; their sum is the original count. Assume a+g≤2d−1, since otherwise there is nothing to show. B contains the upper top point.

* If B has apex one, A and B each have fewer than 2d coefficients. The staircase gives weight at least 2^(j−1) on each half. Both must meet that bound, so induction on B forces it to have at least 2d−1 coefficients. Its coefficient count is at most a+g.
* If B has apex zero, G has apex one. Because B is nonempty, the weight of A is strictly less than 2^j, so the staircase forces a≥d. Hence g<d and G has weight at least 2^j. The identity G=A+B gives weight at most 2^j. Equality means the supports of A and B are disjoint, so G hits the top point from B. Induction on G forces g≥d−1, and hence a+g≥2d−1.

For equality, take the indicator of the r equations x_i=x_(r+1), i=1,…,r, leaving all other coordinates free. It has both antipodes and weight N/d. With y=x_(r+1), its polynomial is P+y(P+Q), where P=∏(1+x_i) and Q=∏x_i. The coefficient count is d+(d−1)=2d−1. The case d=1 is the constant one.

## Delete the top output

Extend the coefficients of the one-hole collar by zero at the missing top. The staircase gives full output at least N/d, so weight below N/d requires exactly N/d full outputs with the top output present. The antipodal lemma forces k≥2d−1. Conversely the equality construction has full output of even size N/d, hence its top *coefficient* is zero (Boolean zeta inversion). Thus it fits the one-hole domain and deleting its top output gives N/d−1. At other budgets the coordinate product on r bits gives N/d; for d>1 it already avoids both top coefficient and top output.

For example at width 127, budgets 8 through 14 require 16 output cells; the first budget allowing 15 is exactly 15. This is compatible with the old minimum deficit because paying seven extra coefficients to remove one cell does not improve the sum. The result is binary Pascal contact geometry, not a prime-gap proof.
