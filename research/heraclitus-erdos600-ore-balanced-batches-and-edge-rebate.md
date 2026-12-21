# Erdős 600: Ore-balanced clone batches with a quadratic edge rebate

The [all-residue uniform-marginal clone construction](https://github.com/eliottcassidy2000/math/blob/4f3794a7415f4947df7cc1e345cf9b883d971562/research/weil-erdos600-equal-clone-batches-all-residue-classes.md) pays for the maximum degree of the page-conflict graph C. Both the degree budget and the discarded quadratic term can be improved for a given input graph. This is a finite stride improvement for [Erdős 600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), not a same-order comparison or a solution.

Let G have n vertices, m edges, each with 1 through b triangle pages. Let xy be an edge of C iff x,y are both pages of some edge of G. Set
```
rho = max(1, ceil((max_{xy in E(C)} (d_C(x)+d_C(y)) + 1)/2)).
```
For empty C put rho=1. The [Kierstead–Kostochka Ore equitable-coloring theorem](https://doi.org/10.1016/j.jctb.2007.07.003) gives a proper equitable rho-coloring C=V_1 union ... union V_rho, because the edge degree sums are at most 2rho-1. Either this or the old max-degree bound can be used; in particular take the smaller of rho and Delta(C)+1. If k rho <= n, each class has at least k vertices.

Choose a class V_i with probability |V_i|/n, then a uniform k-set S of that class. Every vertex has probability k/n. A pair in V_i survives with probability k(k-1)/(n(|V_i|-1)); pairs in different classes do not survive. Doubling an independent set of pages preserves each old edge and increases its book size by at most one. Its exact edge gain is sum_{v in S} d_G(v)+e_G(S), so at least one clone batch gains at least
```
ceil(2km/n + k(k-1)/n * sum_i e(G[V_i])/(|V_i|-1)).
```
When k=1 the second term is zero, and singleton classes contribute zero. If the conflict graph is empty the rebate simplifies to k(k-1)m/(n(n-1)); this holds for any input with b=1. With conflicts, the rebate is a genuine second-word read: it is positive exactly when some original edge lies in a used color class and k>=2. It counts the additional edge between two new twins when their distinct originals were adjacent, not an edge within one twin pair.

The improvement in the size test can be real even abstractly: on a conflict star with d leaves, the old sufficient color budget is d+1 and the Ore budget is ceil((d+2)/2). This star illustrates the coloring test; it is not asserted to arise as a page-conflict graph for every d. In applications compute the edge degrees and the rebate on the **actual** conflict graph, not on a proposed sketch. Neither term addresses paying back the k added sites in the same-order extremal problem.
