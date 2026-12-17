# A Hall test couples the two endpoint addresses

The [stride-two labels](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/research/gilbreath-prime2-stride-two-endpoint-rank-pricing.md) and [low carry pricing](https://github.com/eliottcassidy2000/math/blob/5374f014ddfdc011af898afc291cb170dc0b41cf/research/gilbreath-prime2-ternary-endpoint-low-carry-pricing.md) bound the same contribution from opposite sides. Instead of taking the minimum of the two rank ceilings, one can impose a **single matching constraint on the two addresses**. For the actual anchored terminal collar, the surviving endpoint graph described below must have a matching of size at least **3,933**. Counting 3,933 distinct high labels and 3,933 distinct low labels separately is not sufficient for this test.

## Construction

Use the common physical ribbon and the high projection from the cited stride-two calculation. A surviving high label is a pair (s,k), representing the vector q ↦ binom(q+s,k) after the projection. Use the same label for equal pairs, even across different endpoints. In the low address, change the entire width-P ribbon from values at v=0,…,P−1 to its Newton coefficients: the coefficient at u is Δ^u evaluated at v=0. This is an invertible triangular transform.

For an endpoint with low degree r, add the following permitted edges from its high labels to low Newton indices:
- Its uncut first column A_r(v+c) goes to indices 0 through r. It is an integer-binomial polynomial modulo two of degree at most r, by expanding the numerator (1+z)^(v+c).
- Its second column, if the low carry exists, goes to indices V through P−1, where V=P+r+2−c. The column is zero at v<V; a Newton coefficient of order u<V uses only those zero values. In particular it remains a tail after the change of basis.
- If the high degree is odd, keep only its one surviving high label and use the union of the applicable intervals for that label. A zero factor or a label killed by the high projection adds no edge. Several endpoints using a label also take unions, not sums.

This yields one bipartite graph with the distinct high labels as one shore and the Newton indices as the other. Every neighborhood is the union of an initial and a terminal interval, either possibly empty.

## Rank proof and interval Hall tests

Write the exceptional part after both transforms as H W, where H consists of all named high vectors and one row of W is the total low Newton vector paired with that high label. The support of W is contained in the graph. Any nonzero m-by-m minor of W has a nonzero determinant term and hence an m-edge matching in the graph. Thus rank(HW)≤rank(W)≤matching number, even with arbitrary cancellations or dependencies among high functions. Add only two for the common ternary remainder; projection and Newton transform do not enlarge that remainder. The calibrated free contribution needs at least 3935, giving the stated matching threshold.

For quick necessary tests, cut off the first a and last b indices, with a+b≤P. Let N(a,b) be the number of high labels with any neighbor in the remaining middle interval [a,P−b). Outside that interval a matching can use at most a+b edges. Therefore every pair of cuts must satisfy
```
a+b+N(a,b) ≥ 3933.
```
These two-tail cuts are actually sufficient to recover the graph's matching number, by the bipartite vertex-cover theorem. In any vertex cover, a chosen high label costs one. For a fixed chosen set of high labels, the least possible set of chosen low vertices is the union of neighborhoods of all *unchosen* high labels. That union is itself an initial interval plus a terminal interval, so a minimum cover can be taken in exactly this form. Conversely for any low choice of that form the necessary high labels are precisely the N(a,b) labels meeting the middle. Thus the matching number is the minimum of a+b+N(a,b) over all such cuts, including the case with empty middle.

For instance 4,000 high labels could have 4,000 distinct low neighbors in total, yet if 2,200 of those high labels are confined to the first 2,000 indices the cut at a=2000 already gives at most 3,800. The route test thus catches a shortage in the paired addresses rather than just on either shore. This remains a necessary condition under the same actual prime anchor and published finite gap cap used by the predecessor results; no candidate failing route is asserted to exist.
