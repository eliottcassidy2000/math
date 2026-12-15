# Exact dyadic Witt jet rank at every depth

This adds the missing rank side, for p=2, to [the exact all-depth chart cost](https://github.com/eliottcassidy2000/math/blob/30c93b5ec03bf1d3fd5f5aaa4fda65a72cf4fa35/research/absolute_shtuka_witt_grid_exact_all_jet_chart_cost_20261215.md). The two coordinates have weights 1 and 2. The source's local chart is length-two Witt addition, as described in that note; no change to the original bounded-grid theorem is proposed.

Over F₂, translate the centers (a,0), a=0,1, by the head parameter u with higher increment zero. Then x=a+u and y=a u. On the union of these two parameterized lines the identity y²=(x+1)y holds. Thus every read at weighted degree at most D has a representative A(x)+yB(x) with deg A≤D, deg B≤D−2 (negative degree means zero). The relation reduces the y-degree without increasing weight. The two actual outputs mod u^r are A(u) and A(1+u)+uB(1+u).

The rank at cutoff D≥0 is
[
min(D+1,r)+min(max(D-1,0),r-1)+mathbf1_{Dge r}.
]
The first term is the rank at the first center. In its kernel A=x^r C, possible only for D≥r. Below that threshold only B acts at the second center, contributing the second term. At and above depth r, B already fills all r−1 nonconstant directions; A=x^r adds the missing constant at the second center while vanishing at the first. Hence full rank 2r first occurs at weight r. By ordinary CRT (without the Witt carry), the first full rank is 2r−1. The exact straightening degree from the earlier paper is 2q+1 for r≥2, where q is the largest power of 2 less than r. Consequently the same two marked centers can require a chart correction nearly twice the minimum full-rank read budget.

This is an all-depth finite comparison in characteristic two. It depends on preserving which branch has y=0 and which has y=u; merging the two branches before extracting their jets does not preserve the rank.
