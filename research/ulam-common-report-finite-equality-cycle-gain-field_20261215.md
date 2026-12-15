# The cycle-gain field controls exact finite common-report equality

The [single-circuit coset result](https://github.com/eliottcassidy2000/math/blob/910cb6d618d6d4d8ae57431b1ee8ff3c780da644/research/ulam-common-prefix-circuit-finite-equality-and-one-bit_20261215.md) has a representation-sensitive extension. In a connected linear frame, asking for tightness in *every* basis can force a common subgroup to be a vector space over a larger field than the prime field. Which field is forced is read from cycles of the basis coefficient graph. This is the [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinction: local rectangular fibers can be cheap in each circuit, while simultaneous rectangles impose a compatibility condition on the shared subgroup.

## Setup and exact equality

Let q=p^f, G=F_q^n, with n≥1, and let X_1,…,X_r be independent uniform elements of G. Use r≥2 and take a spanning collection of nonzero linear marks, including this basis. Write every nonbasis mark Z_e=Σ_i c_ei X_i. Consider the bipartite graph with vertices i and e, one edge labeled c_ei for each nonzero coefficient. Assume it is connected.

Choose a spanning tree. Set vertex scalars λ_v≠0 so that λ_e=c_ei λ_i on tree edges. On every other edge put α_ei=c_ei λ_i/λ_e, and put k_0=F_p(α_ei for nontree edges)⊆F_q. Weight each mark by its probability of appearing in any distribution assigning positive probability to **every** linear basis. Then for any discrete common report Y, randomized or not, the weighted sum of marked mutual informations is at most H(Y), in q-ary digits. Equality holds exactly for deterministic reports whose nonempty fibers in the chosen basis have the form

```
(a_1+λ_1 H) × … × (a_r+λ_r H)
```

with H a k_0-linear subspace of G, allowed to vary between fibers.

To prove this, average the independent-basis inequalities over the chosen positive distribution. Each saturates just when H(Y|X)=0 and its basis coordinates are conditionally independent. For deterministic Y, each fiber is uniform, so independence in a basis is equivalent to a Cartesian support. Fix a fiber S_1×…×S_r in the displayed basis. In the basis replacing X_j by Z_e, varying any other X_i in the support of Z_e shows that c_ei(S_i−S_i) stabilizes c_ej S_j. Writing H_i=〈S_i−S_i〉 gives c_ei H_i⊆c_ej H_j. Swapping i,j gives equality, and also shows S_i is a full H_i coset whenever it participates in a row of degree at least two. Connectedness and r≥2 ensure that every basis vertex participates in such a row. For a degree-one row its subgroup is just the scalar image of its sole basis subgroup. In this way each row has a common subgroup H_e=c_ei H_i on all its incident edges.

Along the tree these subgroups have the form H_v=λ_v H. Remaining edges require α_ei H=H. The scalars preserving H under inclusion form a subring containing F_p; it is a field because it is contained in a finite field. Thus these conditions amount exactly to k_0-linearity. Conversely any box of the stated form maps under each individual mark into a coset with size |H|. Any basis map is injective and maps the full box, of size |H|^r, into a product of r cosets of size |H|; hence it fills that product. This proves all-basis independence, not just independence for the chosen exchanges.

The field does not depend on the chosen spanning tree or basis: after scaling the marks by λ_v, all normalized coefficients lie in k_0. Any other basis change and tree normalization can then be performed over k_0, so the field computed there is contained in k_0. In the reverse direction, initial scalings of individual marks have no effect on any normalized cycle gain, because vertex factors telescope. Thus the second computation can be taken back to the first and the two fields agree.

## Exact finite alphabet test and a four-mark obstruction

Write d=[k_0:F_p]. With a hard cap of q^b report values, 0≤b≤rn an integer, the upper bound b is attained exactly when

```
r d divides f b.
```

Indeed, attaining b forces q^b equally likely fibers. Each fiber has size |H|^r=p^(d r dim_(k_0) H). Conversely choose H of the required codimension and report all its scaled basis cosets. The resulting equality is genuine even against arbitrary nonlinear reports. This is for the specified full-basis weight vector, not every point of the rank polygon.

Take r=2, n=1 over F_4, and let α satisfy α²+α+1=0. The three marks X,Y,X+Y have k_0=F_2, and a single F_4 digit can attain the weighted ceiling. Add X+αY: the new coefficient graph has a cycle whose gain is α or its inverse, so k_0=F_4. One digit now cannot attain the ceiling. Thus overlapping circuits can eliminate a finite-budget equality even though each individual circuit permits it. This comparison uses the uniform-basis weights separately in the three- and four-mark frames. Among all 65,535 nonempty input subsets, with three marks there are 12 four-point rectangles in all bases in addition to the 16 singletons and the full fiber. With all four marks there are only the singletons and the full fiber. To replay, compute each marked projection and verify that the product of the projection sizes for every pair equals the subset size.

This is a conditional description on a supplied uniform finite linear frame. It does not exhibit those coefficients in the released Lean equalizer or price additional nonlinear Witt guards.
