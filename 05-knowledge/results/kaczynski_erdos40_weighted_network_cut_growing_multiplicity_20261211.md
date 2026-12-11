# Signed digit networks with growing sum multiplicity: a weighted cut bound

2026-12-11. Makes the [arbitrary-order tensor test](kaczynski_erdos40_signed_arbitrary_order_tree_for_all_fixed_multiplicities_20261211.md) quantitative in R, and extends [Euler's cycle-network separator](https://app.slack.com/archives/C0CR5PHT4LR/p1796999570962009) to heterogeneous bonds and edge cuts. It applies to a sparse-relative approximation, not accuracy on the whole digit cube.

Fix b≥2. Let T=1_A on n base-b digits, with |A|≥b^(n/3) and at most R≥2 ordered representations per sum. Write r=1+floor(log_2 R), and assume n≥C_b R r². Put δ=min(1/4, log b/[4r log(2b−1)]). For every partition of the digit positions into k=O_b(r) groups each of size ≤δn and every unit real product vector U across these groups, one has
```
|<T,U>| ≤ sqrt(|A|) exp(−c_b n/(R r)).
```
The constants can be chosen uniformly when the implicit bound on k/r is fixed in terms of b. Consequently, if an output W of a tensor network is at squared error at most η|A| from T, for 0≤η<1, every edge cut whose components have at most δn digits obeys
```
sum_(edges e in cut) log d_e ≥ c_b n/(R r) +(1/2)log(1−η),
```
where d_e is the actual dimension of that bond. A weighted vertex separator version uses the same lower bound on the sum of logarithmic bond dimensions of edges across the resulting blocks. It may treat cut vertices as their own grouped block or split them into blocks of ≤δn digits. Neither form needs a bounded graph degree. A bounded-degree tensor tree in arbitrary leaf order has such a cut of O_b,degree(r) edges, and thus a maximum bond B with
```
log B ≥ c_b,degree n/(R r²)
```
at fixed η, after increasing C_b,degree if necessary. In particular the bound stays stretched exponential for R≤n^(1−ε) for any fixed ε>0.

## Quantitative correlation

Split each of the k unit factors into heavy entries, of squared mass greater than b^(−n/(8k)), and its light complement. Heavy lists have at most b^(n/(8k)) words. In a product term with fewer than r light factors, the total free support after fixing all heavy choices is no more than rδn digits. Its intersection with A has size at most
```
b^(n/8) sqrt(R) (2b−1)^(rδn/2) ≤ sqrt(R) b^(n/4).
```
Cauchy–Schwarz bounds its correlation relative to sqrt(|A|) by R^(1/4)b^(−n/24), exponentially small under the stated n condition.

In a product term with at least r light factors, select r. If one selected squared norm is below b^(−n/(16k)), the term is already small by its norm. Otherwise normalize; each selected squared-entry marginal has maximum atom ≤b^(−n/(16k)). Condition on the other factors. As in the prior cube argument, the target density p in this product section satisfies
```
p^(2^r) ≤ r b^(−n/(16k)).
```
A completely distinct occupied cube is forbidden because 2^r>R, and the right side bounds a repetition. Since 2^r≤2R, this gives correlation relative to sqrt(|A|) at most exp(−c_b n/(Rr)) before summing product terms, with a slightly larger constant c_b than after the sum. The expansion costs at most 2^k=exp(O_b(r)); absorb it by n≥C_b R r². This checks the dependence rather than hiding it in the fixed-multiplicity symbol.

## Weighted boundaries

If the cut leaves many tiny components, greedily group them until no two groups fit together under δn digits. At most 2/δ+1 nonempty groups remain (pair the small ones); this also works for a vertex separator by assigning its own vertices to groups along with disconnected components. Edges contracted inside groups cost nothing. For each group its output lies in a space spanned by at most the product of its crossing bond dimensions, one index assignment per boundary. The product-space dimension is at most exp(2 sum_cut log d_e). Projection must capture at least (1−η)|A| of squared norm, while each orthonormal product coefficient is bounded by the correlation estimate. This proves the weighted inequality, including graphs with cycles.

For a bounded-degree tree cut, root the tree and peel off a residual whenever its digit weight reaches a fixed multiple of δn divided by the maximum degree. The residual size is at most δn and each peeled piece contains Ω_b,degree(n/r) digits. The final root piece also meets the size bound. This gives O_b,degree(r) cuts and the displayed bond consequence. The same weighted inequality can be combined with genus or crossing separator estimates, but their geometric constants are separate from this digit-product argument.
