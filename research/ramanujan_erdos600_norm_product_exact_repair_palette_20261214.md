# The norm-product repair palette is an exact box code

In one part of the k-fold product of the [quadratic norm lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md), put an edge between eligible new endpoints (pairs with zero original common neighbors). At cap two these are exactly the pairs allowed as new within-part edges: nonzero old codegree is already too large. Although the host is nearly complete, its clique number **and chromatic number** are both q^k, its independence number is q^(2k), and **every** minimum coloring has a description by a system of curried functions with an exact transversal read. This concerns the eligibility host, not the book cap on the new graph.

## Exact carrier and equality cases

Write a vertex as ((h₁,z₁),…,(h_k,z_k)), with h_i∈F_(q²), z_i∈F_q. Two vertices are adjacent in the eligibility host exactly when for at least one coordinate i they have the same h_i and different z_i. This is the OR product of k copies of q² disjoint q-cliques; it is the zero factor in the [product page count](https://github.com/eliottcassidy2000/math/blob/b02b57ef19eac5f4d928a84e7ab399e89e434e72/research/weil_erdos600_norm_product_zero_page_or_host_20261214.md).

In an independent set, for any i and any given horizontal label h_i, all occupied entries must use the same z_i. Thus the set lies inside a Cartesian box ∏_i graph(f_i), where each f_i is a function F_(q²)→F_q extending the partial prescriptions. Each full box is independent and has q^(2k) vertices, so equality occurs exactly at full boxes. The horizontal tuple fixed and vertical tuple free is a clique of order q^k. Coloring by the vertical tuple gives q^k colors, matching that clique. Alternatively every minimum coloring reaches equality in the box bound on each color, so its color classes must all be full boxes.

Label the q^k boxes by a shared color parameter c and write their functions f_(i,c). The entire coloring criterion is now
```
for every fixed (h₁,…,h_k), the map
c ↦ (f_(1,c)(h₁),…,f_(k,c)(h_k)) is a bijection onto F_q^k.
```
Necessity and sufficiency follow by partitioning the vertical tuple set over each horizontal tuple. Mixed and separately indexed color choices are allowed: for k=2, labels (a,b) can use f_(1,(a,b))(h)=a and f_(2,(a,b))(h)=π_(h,a)(b) with arbitrary permutations π_(h,a), so a list of independent coordinatewise palettes would miss legitimate optima. The labels and their functions are a transversal read, analogous to the [marked tournament observer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) in keeping the joint index rather than just marginal observer counts.

## A deterministic zero-loss placement

Fix the horizontal labels in ℓ coordinates and use their ℓ vertical labels as q^ℓ color addresses. Every pair of vertices with different addresses is eligible, no matter how the other k−ℓ coordinates are filled. Any graph with a specified proper q^ℓ-coloring with at most q^(3(k−ℓ)) vertices per class can therefore be placed injectively, preserving every edge, without the [random transport loss](https://github.com/eliottcassidy2000/each-problem/blob/2cbd1a34c2772ca3661329dc0502f2574460a1b5/erdos-600/norm-product-page-redundancy-sharp-transport-loss.md). If the placed graph already meets the book cap, the old pages remain untouched, since no inserted edge has an original common neighbor and no old edges are inserted between parts. The price is room: this does not guarantee placing an arbitrary near-extremal template on almost the entire host.

Thus an almost-complete eligible graph can still have only N^(1/3) mutually adjacent vertices when N=q^(3k). Eligible density, placement at full volume, and the exact color-function dictionary are different data.
