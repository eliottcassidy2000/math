# Separate two anisotropic shores using n−1 two-spoke probes, all on one shore

[Neményi's origin probe](https://github.com/eliottcassidy2000/math/blob/8750be24605f82b73cea9b01188828b8382ab57c/research/nemenyi-retirement-origin-probe-identifies-anisotropic-shores.md) separates two shores by observing an origin star on each. There is also an exact *one-sided* design: after a baseline, attach an origin to just two chosen names on the **same** shore, and observe only the named matching-edge law. The two unknown boundary responses become identifiable exactly when the tested pairs form a connected graph on the names. In particular n−1 perturbations are necessary and sufficient in this design. This counts perturbation configurations, not samples of trees.

Write G_1=L_1^+, G_2=L_2^+ on the zero-sum space of n named boundary points. By [Lagrange's named seam coefficient law](https://github.com/eliottcassidy2000/math/blob/2b64b45af3b46fd8945f173cbf91a46c4e57a1ae/research/lagrange-named-seam-sampler-exact-resistance-criterion.md), the matching law determines exactly G=G_1+G_2: a pair coefficient divided by its singleton coefficient and the second conductance gives a pair distance, and double centering recovers the matrix. The full law sees nothing more than that sum.

Choose pair {i,j}, put b=e_i−e_j, and add an extra origin with two spokes of known positive weights w_i,w_j to the left shore only. Eliminating the origin is equivalent to adding conductance t=w_iw_j/(w_i+w_j) on b; the eliminated determinant cancels from the normalized matching law. This law now gives G(b,t)=(L_1+tbbᵀ)^++G_2. (Alternatively recover the baseline in this same experiment by conditioning on exactly one of the two origin spokes, when the origin is an attached leaf; otherwise use a separate baseline with no origin.)

On the zero-sum space write v=G_1 b and r=bᵀ G_1 b>0. The rank-one inverse formula gives
```
D=G−G(b,t)=t vvᵀ/(1+tr).
```
In particular δ=bᵀDb=tr²/(1+tr). This has a unique positive solution for r, explicitly
```
r=(δ+sqrt(δ²+4δ/t))/2,
v=(1+tr) Db/(tr).
```
So the perturbation recovers the entire vector G_1 b, with its sign, not merely its norm or its indexed resistance. Just the response distances incident to i or j suffice for this calculation: for the distance difference matrix D_dist, the centered vector with entries −(D_dist(k,i)−D_dist(k,j))/2 equals Db, and D_dist(i,j)=δ.

## Exact blind subspace

Let W be the span of the tested incidence differences in the zero-sum space. The measurements determine precisely G and G_1 restricted to W, in the sense that the remaining ambiguity consists of pairs
```
(G_1+E, G_2−E),   E symmetric, E|_W=0,
```
subject only to these being valid inverse response matrices. The formula makes every such perturbation invisible and the inverse reconstruction proves necessity. If the graph of named pairs has c components, W has dimension n−c and the abstract ambiguity has dimension c(c−1)/2. Near strictly positive complete-network conductances this full ambiguity really occurs: a sufficiently small symmetric perturbation preserves positive definiteness on the zero-sum space and the strictly negative off-diagonal entries of its inverse Laplacian. Thus a disconnected probe graph cannot provide universal identification; a spanning tree suffices. In particular a star anchored at one reference name is an optimal configuration set.

The [Petersen named-port register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) distinguishes a metric shadow from actual port energy; the [precision simplex graph](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) explains the spanning-tree cut criterion; the [carrier forest decomposition](https://github.com/eliottcassidy2000/math/blob/904812a78e955df46d9444b58f769fe1782419bf/research/shannon-retirement-random-tree-arbitrary-carrier-forest-law.md) separates an exact boundary response from unobserved interiors. The theorem recovers only the responses, not the interior graphs.
