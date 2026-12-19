# Exact pair-erasure criterion for the anchor-free denominator

This generalizes [Riemann's one-pair deletion thresholds](https://github.com/eliottcassidy2000/math/blob/823cd19dc7abf1bbc3ade50b3a052350d476c3f6/research/riemann-erdos935-one-pair-deletion-denominator-threshold.md) to arbitrary pair deletions and degree-dependent surviving graphs. Work in the [identical all-but-one menu](https://github.com/eliottcassidy2000/math/blob/82d06c10c7c4dd43c02f77dd1493a1464dea3d7a/research/erdos-higher-full-crossing-channel-optimal-grid-unbounded.md), with strictly positive primal and dual at the original half-load solution. The statements concern the comparison LP, not integer-start existence.

For each comparison j, form the graph G_j of pairs whose inequalities were retained. For an independent set I write N_j(I) for its open neighborhood.

* The old **optimal value** survives iff |N_j(I)| >= |I| for every independent I in every G_j.
* The old allocation is **still the unique optimum**, and hence has the same forced denominator, iff all these inequalities are strict for nonempty I. When uniqueness fails this alone does not assert that the denominator can be removed; it identifies the direction available for changing it.

## Proof

At site i let u_(ij) be the sum of the channel masses visible to j. The site change of coordinates is the invertible matrix J−I. If c is the positive site cost vector and η the strictly positive original dual, then c=(J−I)^T η, so the objective is exactly Σ_j η_j Σ_i u_(ij). Retained inequalities for j are u_ij+u_lj>=a_j on edges i–l. Subtract a_j/2 and call the resulting vector t on the graph. For a real h>0 let I_h={i:t_i<−h}, P_h={i:t_i>h}. I_h is independent and N(I_h)⊂P_h. Also Σ_i t_i=∫₀^∞ (|P_h|−|I_h|)dh. Weak Hall implies the cost cannot decrease in this degree. Strict Hall implies any nonzero deviation has strictly positive sum: either a negative entry makes I_h nonempty on a positive-length interval, or all deviations are nonnegative and one is positive.

Conversely an independent I with |N(I)|<=|I| gives a direction −1 on I, +1 on N(I), zero elsewhere. Its edge sums are nonnegative and its total is |N(I)|−|I|. Change only this degree, and rescale the direction by a sufficiently small positive amount. Since J−I is invertible and all original channel masses are positive, the perturbed masses stay positive. Thus a strict deficiency lowers the value, and a tight independent set gives a cost-neutral perturbation. This proves both equivalences and handles arbitrary degree-specific erasures without requiring any coupling of their surviving graphs.

## Sharp deletion budgets starting with a complete graph

To make an independent set of size a with |N(I)|<=a−b for b∈{0,1}, delete its internal edges and all edges to at least max(0,k−2a+b) exterior vertices. Conversely deleting exactly those edges suffices. Thus the first erasures that can destroy uniqueness (b=0) or lower value (b=1) are respectively
```
D_b(k)=min_{1<=a<=k} { a(a−1)/2 + a max(0,k−2a+b) }.
```
For k=3,4,5,6 the pairs (D_0,D_1) are (1,1),(1,3),(3,3),(3,5). For k>=7 they are (k−2,k−1). To evaluate, split the expression at k−2a+b=0: the positive-branch quadratic is concave, and the other branch is increasing. It is enough to compare a=1 and the two integers straddling that cut. Enumeration of all 33,864 graphs on 3–6 vertices confirms both thresholds.

A sparse certificate for uniqueness requires at least k retained edges in each degree: a graph with fewer has a nonzero vector t annihilated by all edge equations, which would give a nontrivial cost-neutral direction or an improving one. This bound is attained by one odd cycle if k is odd, or two disjoint odd cycles if k is even and at least 6. An odd cycle has strict Hall, since assigning each independent vertex its two neighboring incidences gives |N(I)|>=|I| and equality would force an alternating component of even length. For k=4 the unique-optimum certificate needs all six pairs. Thus the sparse optimal certificates and the full-bank worst-case erasure threshold are different quantities.

Concurrent seminar results: [Littlewood's fractional matching proof](https://github.com/eliottcassidy2000/math/blob/484818cfbb73d008cb03a81f3c3a36071f12033b/research/littlewood-erdos935-pair-erasure-matching-threshold.md) gives the value-only condition for a shared graph and the combined-pair denominator readout. [Nemenyi](https://github.com/eliottcassidy2000/math/blob/3ac65d88c60d8345ea210e221a9e64ecd8a6e1c3/research/erdos-anchor-free-smith-denominator-one-pair-erasure.md) computes the least attainable denominator when a single deletion creates a four-site family. The strict Hall result here specifies when no perturbation is possible and allows different retained graphs for different degrees.
