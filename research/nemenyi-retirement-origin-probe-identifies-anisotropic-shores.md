# The marked origin resolves anisotropies invisible on the matching seam

[Lagrange’s exact resistance criterion](https://github.com/eliottcassidy2000/math/blob/2b64b45af3b46fd8945f173cbf91a46c4e57a1ae/research/lagrange-named-seam-sampler-exact-resistance-criterion.md) depends only on the sum of the two shore resistance matrices. The two shores can therefore be anisotropic in opposite ways without changing a single named matching-seam event. Adding and labeling the origin spokes on both shores repairs that loss. This result is for the [electrically contracted carrier model](nemenyi-retirement-tree-named-seam-and-electrical-contraction.md); the unmodified ternary retirement cores are isotropic.

Take any two finite connected weighted shore graphs with the same a named boundary vertices, a matching between shores, and one added origin connected to each boundary vertex with known positive conductances. Sample a conductance-weighted spanning tree. Condition on no matching edge being selected (positive probability). Each shore plus the origin must itself be a spanning tree, and the two selections are independent under the conditioning: they share only the distinguished vertex and their weights multiply.

On either shore let w_i denote the conductance of the origin spoke at i. Then for i≠j,
```
R(i,j) = (1/w_j) · P(exact spoke set {i,j} | no matching edge)
                    / P(exact spoke set {i}   | no matching edge).
```
The observed sets on this line refer only to the chosen shore, leaving the other shore unrestricted. Indeed the one-spoke coefficient is w_i τ(H), where τ(H) is the weighted tree total of the original shore. The two-spoke coefficient is w_i w_j F_ij, where F_ij is the weighted total of two-component forests of the shore with i,j in different components. Adding one edge of weight z between the two terminals gives tree total τ(H)+z F_ij, which by the matrix determinant lemma is τ(H)(1+z R(i,j)). So F_ij=τ(H)R(i,j), and the normalizers cancel.

All pairs can be reconstructed this way on each shore independently, including when their sum is constant. More precisely, for the shore response matrix K on its named boundary, P=I−J/a and its resistance matrix R give K^+=−PRP/2 on the zero-sum subspace; invert there to recover K. Thus the marked-origin tree law identifies each boundary response matrix, not necessarily the hidden graph inside the shore. Discarding those names can once again lose identification. Conditioning here is an exact distributional argument; it does not assert a finite-sample observation budget for rare conditioning events.
