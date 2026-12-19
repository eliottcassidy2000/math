# Weighted mixed-power staircases: exact Smith slots and endpoint seams

[Gauss's unweighted mixed-power board](https://github.com/eliottcassidy2000/math/blob/5878ef7f4ad3d07312f119aef8bc27e6fba59a73/research/gauss-mixed-power-floor-board-exact-rank-staircase.md) replaces ij by i^s j^t. [The weighted ordinary board](./floor-zero-product-block-weighted-smith-and-proper-rank.md) keeps actual block sums. Combining the two gives a weighted mixed-power observer with an exact inverse-corner rule for deleting endpoints.

At p^e, index rows and columns by truncated valuations i,j=0,…,e, and retain entries with si+tj≥e. Their weights from the additive-order labels are φ(p^(e−i)) and φ(p^(e−j)). Use s,t>0. Collapse identical unweighted row (or column) types, retaining the least additive-order label in that class. This is also an integral collapse of the weighted board: all other weights in the class are multiples of the retained weight, so integer subtraction clears their rows or columns. No actual multiplicity is assigned to an extra independent direction.

## Full Smith diagonal on one slot

Order the distinct rows from least to most permissive and columns from most to least permissive. Their unweighted board is the lower triangular all-ones staircase L of size m=1+ceil(e/max(s,t)). For s≥t the row thresholds strictly decrease until zero; for s<t they fall by at most one until zero. This counts the distinct levels and gives the staircase.

Let u_i and v_j be the retained weights in this ordering: u_i falls by divisibility, v_j rises by divisibility, and u_m=v_1=1. Then the full weighted board has nonzero Smith entries
```
1, and the m−1 adjacent seam products u_i v_(i+1).
```
Order those products by their p-powers, which orders them by divisibility. In particular they all contain (p−1)^2.

Here is an elementary proof of *all* the minors. A k×k minor of L with increasing rows r_i and columns c_i is nonzero (and then 1) exactly when c_i≤r_i<c_(i+1) for i<k and c_k≤r_k. Subtract consecutive selected rows to see the disjoint column blocks. At any observation prime, weights are monotone in the corresponding valuation. So with rows fixed the cheapest columns are c_1=1, c_i=r_(i−1)+1. Choose r_k=m, minimizing its weight, and then select whichever k−1 of the seam products have the smallest valuations. This computes each determinantal divisor. Since each seam has the same (p−1)^2 factor, there is one ordering of the p-powers that works simultaneously at every prime. Full boards for arbitrary n tensor across CRT; Smith valuations of tensor slots add prime by prime.

## Rank of the proper board over an observation field

Deleting additive orders 1 and n from both sides is not the same as deleting the zero residue only. The following retains precisely the endpoints relevant to proper nontrivial divisors.

If ℓ divides φ(n), the order-n endpoint is already zero. A factor with ℓ|p−1 retains only its valuation-e state; a repeated ℓ factor retains valuation e and e−1, whose unweighted local block is all ones. All other local factors leave their full staircase size m_p. Let M be the product of m_p over these other factors. A repeated ℓ factor creates a duplicate of the surviving valuation-top row and column, so deleting order 1 loses no rank: the proper rank is M. If there is no repeated ℓ factor, an all-ones row is duplicated exactly when s≥2 and a surviving factor has e≥2, and likewise the all-ones column with t. The proper rank is then M minus one for each nonduplicated all-ones endpoint (and zero if M=1). To see why each distinct endpoint costs one, use the inverse-corner argument below.

If ℓ does not divide φ(n), all weights are units. Put M=∏m_p and write r_s(e)=1+((e−1) mod s), likewise r_t(e). Track endpoints in the collapsed staircase as follows:
* The **least-permissive row** survives deletion if some local factor has s<r_t(e), since then the first two valuation rows have the same threshold. Otherwise delete this row.
* The **all-ones row** survives if s≥2 and some e≥2; otherwise delete it.
* For the **least-permissive column**, use t<r_s(e). For the **all-ones column**, use t≥2 and some e≥2.

Let R,C be the marked row and column sets actually deleted. The proper rank is M−|R|−|C| plus the rank of the selected corner of the inverse. With inverse rows ordered (all-ones column, least-permissive column) and inverse columns ordered (least-permissive row, all-ones row), the full corner is
```
[ 1   0 ]
[ d   1 ],    d=(-1)^ω(n) if every m_p=2, and d=0 otherwise.
```
Indeed each L inverse has diagonal ones and subdiagonal minus ones. Tensoring its four corners gives exactly this matrix. The complementary-rank identity follows by mapping vectors in the kept-column subspace whose image is supported on removed rows through the invertible full matrix; the removed-column coordinates of that inverse image impose exactly the corner constraints. The same argument for a single removed all-ones endpoint on each side uses their inverse corner zero when M>1.

For example on the 132 board in characteristic 5, the proper weighted ranks for (s,t)=(1,1),(2,1),(1,2),(2,2) are 4,3,3,4. Making one exponent larger removes a direction, making the other larger restores it: on that last board both deleted endpoints have substitute representatives. This is a statement about marked endpoint multiplicities, not monotonicity of the full staircase. An exact replay of 11,920 cases (2≤n≤150, s,t≤4, and ℓ=2,3,5,7,11) matched direct modular elimination.

This extends the [weighted zero-product pairing](./floor-valuation-global-smith-and-weighted-zero-product-matches.md), [companion chart gluing](./companion-weighted-chart-exact-rank-one-and-return-torsion.md), and [integer matching seam](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md). In each case deleting a marked endpoint and collapsing indistinguishable types are distinct operations.
