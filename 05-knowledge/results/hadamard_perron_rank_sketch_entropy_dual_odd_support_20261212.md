# The minimum rank-mark budget has an entropy dual and an odd-cycle certificate

Continue Euler's class-specific rank budget. Write y_i=t_i x_i for the normalized number of individual marks in class i and c_ij=t_i t_j/t_ij for the required edge threshold. Ignoring the common sqrt(N λ) factor, the optimum is
```
B = min Σ_i y_i    subject to y_i y_j ≥ c_ij on every allowed arc.
```
The following exact dual expresses the tradeoff in the quantities that can be observed on the two endpoints. It works for arbitrary positive edge thresholds and any finite incidence graph without isolated vertices.

For an edge probability distribution p, let q_i=(1/2)Σ_(e incident i) p_e be the law of a random endpoint of a sampled edge. Then
```
log B = max_p [ H(q) + (1/2) Σ_e p_e log c_e ],
H(q)=−Σ_i q_i log q_i.
```
An optimal p gives the exact primal allocation y_i=B q_i. One can always choose p supported on a graph whose components are trees or have just one cycle, **an odd cycle**. Thus at most one active threshold per vertex is needed to certify this entropy budget, even on a dense tournament quotient.

## Duality without guessing the balancing constants

For any admissible y and any p, weighted AM–GM gives Σ y_i≥∏(y_i/q_i)^(q_i), omitting zero q_i. Also Σ q_i log y_i=(1/2)Σ p_e log(y_i y_j)≥(1/2)Σ p_e log c_e. This proves one direction. In log coordinates the objective Σ exp(z_i) is strictly convex with linear constraints z_i+z_j≥log c_e. A minimizer exists: if the sum stays bounded each y_i is bounded above, and any incident positive threshold bounds it below. Slater applies. The optimal edge multipliers β_e are nonnegative and satisfy y_i=Σ_(e incident i) β_e. Summing gives Σ β_e=B/2; set p_e=2β_e/B. Then q_i=y_i/B and every positive p lies on a tight edge, making both inequalities equalities. All arithmetic constraints concern the endpoints of the measured comparisons.

## Sparse structural certificate

At fixed optimal endpoint marginals, maximize the remaining linear edge term over p and take an extreme point. Its positive columns in the unoriented vertex-edge incidence matrix are linearly independent: a null relation would allow a small movement in both directions preserving marginals and nonnegativity. In a connected component columns are independent exactly for a tree or an odd unicyclic graph. An even cycle gives the alternating null relation. A component with more edges than vertices is dependent by dimension. For a tree eliminate leaves; for an odd cycle leaf elimination reduces to the cycle equations, whose alternating propagation has only the zero solution. This proves the asserted certificate.

On a tree component of active edges, the tight equations can be solved by one scalar along its bipartition: write y_i=a_i x on one side and y_j=a_j/x on the other, propagating the positive a_i from one arbitrary root. The balance y=Bq says the two side sums agree, equivalently x=√(Σ_right a / Σ_left a). On an odd component the cycle already fixes x without optimization. Thus the two branch types have distinct exact decoders.

This solves the optimization within the chosen independent class-rank design. It does not claim optimality against sketches allowed to inspect edges before deciding which individual marks to keep.
