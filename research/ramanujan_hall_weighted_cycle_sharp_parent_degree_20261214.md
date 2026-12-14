# Weighted Hall shapes attain the full parent-count degree on a cycle

For every n >= 3 a cycle on n parents, with two-parent rows and all original coefficients equal to (1,3), attains proxy error of algebraic degree n. The prescribed shape is (1,3) on all but one row and (2,3) on that row. This makes the [column-count upper bound](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md) sharp with the common alphabet {1,2,3} in *both* the original coefficients and the prescribed shapes. Compare the [unweighted cycle theorem](https://github.com/eliottcassidy2000/math/blob/376b0037bff0d16779c8b50b4f0d46d682b388af/research/erdos600_hall_cycle_gauge_error_sharp_algebraic_degree_20261214.md), where equal within-row shape enforces degree at most n−1. The motivating [hub example](https://github.com/eliottcassidy2000/math/blob/1729a9255e500999a20ad99388c5ca8392e86111/research/erdos600_hall_gain_hub_pin_list_sharp_lower_bound_20261214.md) likewise separates a prescribed gain from the coefficients that price the physical objective, though it addresses exact leakage rather than proxy error.

## Cycle identity and local certificate

Number vertices by i modulo n and orient e_i from i to i+1. Original outgoing coefficient is 1 and original incoming coefficient is 3 at each vertex. Let the shape of e_i at its two endpoints be (r_i,3), with r_i=1 except one r_i=2. A positive proxy with outgoing coefficient A_i and incoming coefficient B_i has a common positive gauge exactly when
```
product_i (A_i/B_i) = product_i (r_i/3) = 2/3^n.
```
Necessity follows by multiplying e_i's two coefficients' ratio, equal to (r_i/3) mu_(i+1)/mu_i. Sufficiency follows by successively solving the indicated gauge ratios, then assigning one amplitude per row; the displayed product closes the circuit.

At trial error e<1 one vertex has |A_i−1|+|B_i−3|<=e. Its maximum A_i/B_i is (1+e)/3. Indeed it is enough to raise A_i and lower B_i and spend the full budget. If u of the budget goes to the first, the ratio is (1+u)/(3−e+u), which increases with u since 2−e>0. Thus every feasible proxy satisfies (1+e)^n>=2. At alpha=2^(1/n), put A_i=alpha and B_i=3 everywhere. The gauges exist by the product identity and the error is alpha−1<1. This attains the lower bound. The error has degree exactly n because X^n−2 is Eisenstein at 2, and translation by 1 preserves the degree.

## Weighted dual certificate, in the LP variables

Choose a positive cyclic frame mu^* with r_i mu^*_(i+1)=alpha mu^*_i. Put q_i=1/mu^*_i, so q_i r_i=alpha q_(i+1)<3q_(i+1). For any trial gauge m and row amplitude s_i the weighted scaled error on row e_i is
```
q_i |r_i s_i−m_i| + q_(i+1)|3s_i−3m_(i+1)|
    >= q_i(r_i m_(i+1)−m_i).
```
This is triangle inequality and the displayed strict price comparison. Sum over rows and move each recipient term to its parent: the lower bound is (alpha−1) times sum_i q_i m_i. If the trial maximum physical column error is e, the same weighted total is at most e times that sum. Complementary equality occurs at the constructed frame with each s_i=m_(i+1). This certificate explains why all n budgets may participate even when the row graph is a bipartite cycle.

The prescribed within-row weight is essential here. Absorbing it into rescaled data would also rescale the cost of an incidence; that does not preserve a physical column l1 error. The weighted proxy result is not a counterexample to the ordinary n−1 cycle theorem, nor a result on the pointwise Erdős #600 gap.