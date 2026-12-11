# Replicated registers and genuinely multiblock group closure

This extends [Shannon's sharp two-block diagonal tradeoff](https://github.com/eliottcassidy2000/math/commit/b7c8dfe6c292d18d308ff7ce12063172cc2027b8). There are two different multiport generalizations. Repeating one read k times is still diagonal; dividing a face closure into k consecutive blocks need not repeat any one read.

## A. Exact k-copy diagonal

Let the target be the uniform law of (X,…,X) on N diagonal cells. For a mixture of M k-fold product laws to retain overlap T/N, set floor(T)=Mq+r with 0≤r<M, and θ=T−floor(T). The necessary and sufficient condition is
```
(M−r)q^k + r(q+1)^k + (q+θ^(1/k))^k − q^k ≤ N.
```
In particular for fixed 0≤ε≤1−2^(1−k) the minimum M/N is 1−[(2^k−1)/(2^k−2)]ε+o(1).

Proof: clip and allocate diagonal mass to the components in units of 1/N. Hölder charges each allocation d the cost (Σ d_i^(1/k))^k against the total component-weight budget N. This cost is concave: expanding the integer power gives a sum of weighted geometric means. Thus each coordinate can be assigned to one component by minimizing the allocation cost on the product of simplexes. For one component with load s, minimizing Σ d_i^(1/k) fills whole unit caps before one partial cap. The resulting cost is concave between successive integers by the binomial expansion, so at most one component needs fractional load. Discrete convexity balances the full caps: if a load with more full caps than another exceeds it by at least two, shifting a cap reduces cost even when either load is fractional. If the loads differ by just one, putting the fractional cap with the smaller full-cap load is cheaper, by monotone marginal fractions. This yields the displayed formula. Conversely in each group choose all k marginals proportional to d_i^(1/k), with weight equal to its cost/N, and add any leftover weight to an existing component. In the first range, whole singleton and doubleton groups give the limit; the supporting line through (1,1) and (2,2^k) gives the lower bound.

## B. Uniform k-way group-product closure

Let G be a finite group of size K and take k coordinates uniformly conditioned on x_1⋯x_k=1. Put N=K^(k−1). For arbitrary product-mixture approximants, writing M_ε for the least number at TV error ε, we have
```
M_ε ≥ (1−k ε)N.
```
If G has an involution, for fixed 0≤ε≤1/2 a construction gives
```
M_ε ≤ (1−(2−2^(1−k))ε)N + O_k(1).
```
These bounds are not claimed to match for k≥3. Already at zero error the number of components is K^(k−1), not K.

Lower bound: in a product component let s be the probability of closure. The mode probability of every coordinate is at least s, since fixing the other coordinates leaves just one correct value. Select the modes in coordinates 1 to k−1 and then their unique valid last coordinate. By the union bound the closure mass outside the resulting cell is at most (k−1)(1−s). Over all components their weighted off-closure mass is at most ε. The chosen list has at most M cells, which contribute at most M/N to overlap with the target. Everything else contributes at most (k−1)ε. Use overlap ≥1−ε.

Upper bound: fix H={1,h} of order two. Write p_i=x_1⋯x_i, with p_0=p_k=1; partition valid tuples by the left-multiplication cosets H p_i for i=1,…,k−1. For fixed chosen representatives p_i, each product box has coordinate i in {p_(i−1)^(-1)p_i, p_(i−1)^(-1)h p_i}. These are not assumed to commute. Multiplying them telescopes: exactly the even-parity half of this binary k-box lies on closure, comprising the given coset cell of D=2^(k−1) valid tuples. On a whole box put weight 2D/N and use uniform independent bits, delivering each of the D good tuples its full cap and spending D/N on bad tuples. To error ε, use floor(εN/D) whole boxes, discard about εN other valid tuples, and represent the remaining retained tuples by singletons. There is room to do so for ε≤1/2; rounding alters the count only by O_k(1). No commutation or normality of H is needed.

For permutation registers restricted to prescribed parity cosets, the same box construction applies with H an even involution, and the same lower bound uses uniqueness of the last coordinate. To use these bounds for actual face blocks one must separately control TV between their register law and uniform closure and then lift by conditional block sampling. The theorem does not identify this closure law with replicated Rule 30 panels.
