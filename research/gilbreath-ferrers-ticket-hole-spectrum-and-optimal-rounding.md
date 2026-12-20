# The full integer-ticket hole spectrum and optimal rounding in the separated regime

[Euler's largest-hole formula](https://github.com/eliottcassidy2000/math/blob/84e193548dbc0d29f143c26ab57e97f0f001ae6f/research/euler-ferrers-integer-ticket-largest-hole.md) allows arbitrary overlap. Here assume the stronger hypothesis 0<r<1/(N+1). There are N tickets spread over m positive labels, 1<=m<=N. In one normalized strict marginal class the budget set is
```
E = {(1-r)/N * sum_(i>=0) d_i r^i : d_i in D},
```
where D is the set of distinct integer subset sums of the label ticket counts. Let K=|D|, and let g_1,...,g_(K-1) be its consecutive integer gaps. Put L_j=(1-r)g_j/N-r. The full open-hole spectrum consists of the lengths r^h L_j with multiplicity K^h for each j and h>=0, with tied lengths added. Indeed the K first-row hull intervals of length r are strictly disjoint because consecutive digits differ by at least one. The intervening holes have lengths L_j>0. Every remaining hole is inside one copy, and repeated descent classifies every positive-length hole. The budget set has zero length because K r<1; its Hausdorff dimension is log K/log(1/r), by the separated equal-scale construction.

## A single ticket vector is optimal at every rounding tolerance

There is a ticket vector with K*=min(N+1,2^m) distinct digits whose consecutive gaps differ by at most one. If N<=2^m-1, build a complete sequence taking each next ticket count as the smaller of the previous subtotal plus one and the remaining tickets minus one per slot still needed. If the latter bound is taken, fill all subsequent slots with single tickets. All partial subset sums are intervals, and capacity 2^m-1 guarantees completion (order of labels is immaterial).

For N>=2^m-1 let a=floor(N/(2^m-1))>=1 and write N-a(2^m-1) in binary on m places. For j=1,...,m take a gap b_j=a+e_j, where the bit e_j carries place value 2^(m-j), and give label j ticket count equal to the previous subtotal plus b_j. Induction on j gives final subtotal N. The two translated digit sets at step j are disjoint and have bridge b_j, while every old gap is copied twice; so b_j appears with multiplicity 2^(m-j) in the final gap list. This attains K* and gives the desired two consecutive gap lengths. Exact enumeration checked 955 parameter pairs with N<=100 and m<=min(N,10).

For any tolerance u>=0, the fraction of budgets that can be rounded **down** by at most u is
```
sum_(h>=0) K^h sum_j min(u,r^h L_j).
```
Each hole contributes the initial u-length piece, clipped by hole length. At fixed K and sum of digit gaps N, the inner sum at each scale is a sum of concave functions of the integer gap lengths. Transferring one unit from a gap to one smaller by at least two cannot decrease it. Thus the balanced gap list optimizes every tolerance simultaneously among digit sets of cardinality K*. It is globally optimal too: any smaller digit set can first be enlarged by adding arbitrary missing integer digits until size K*, even if that intermediate larger set is not a subset-sum bank. Enlargement only adds attainable budgets, hence cannot worsen one-sided rounding. The balanced optimum at K* really is a ticket bank by the construction above.

Likewise, if R is the deficit from rounding a uniformly drawn budget down to the largest attainable spend, then for s>0
```
E[R^s] = sum_j L_j^(s+1) / [(s+1)(1-K r^(s+1))].
```
Integrate x^s over each hole and sum the geometric generations. The balanced bank minimizes all these moments and maximizes dimension at once. In particular mean missed spend is sum_j L_j^2/[2(1-Kr^2)]. This theorem prices within-class budgets under strong separation, not cross-class substitution or any prime-gap assertion.
