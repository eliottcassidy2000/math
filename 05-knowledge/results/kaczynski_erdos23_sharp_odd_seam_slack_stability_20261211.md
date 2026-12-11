# Exact weighted linear stability from odd-seam slack

The [odd-cycle stability read](https://app.slack.com/archives/C0CR5PHT4LR/p1796971470315079) uses an alternating sum of nonnegative edge slacks to recover each near-balanced mass. There is a sharp formula for the same inverse problem on an arbitrary connected nonbipartite graph. This is a local linear stability theorem for graph weights, not a proof of unrestricted Erdős #23.

Let c_e>0 be arbitrary edge weights, let x_v be signed deviations (for instance w_v−a), and assume x_u+x_v≥0 on every edge. Put s_e=x_u+x_v, T=Σ_e c_e s_e and deg_c(v)=Σ_{e∋v} c_e. Write vol_c for the sum of weighted degrees and N(I) for the open neighbor set of an independent set I. Then the sharp inequalities at a marked vertex v are
  −T/D_−(v) ≤ x_v ≤ T/D_+(v),
where
  D_+(v)=min_(I independent,v∉I) [vol_c(N(I)∪{v})−vol_c(I)],
  D_−(v)=min_(I independent,v∈I) [vol_c(N(I))−vol_c(I)].
For unweighted odd cycles both costs are 2 and the bound is exactly half the sum of slacks, recovering the earlier odd-cycle argument. The formula also handles any system of linked seams once one has nonnegative linear edge slacks on the retained graph.

Proof. Normalize x_v=1 for the positive inequality or x_v=−1 for the negative one. Clip every x_i to [−1,1]. This preserves the inequalities and can only decrease every edge slack: an originally x_i<−1 can only meet x_j>1, and the clipped sum is then zero; all other possible changes only decrease the slack. For t∈(0,1) take I_t={i:x_i≤−t}, P_t={i:x_i≥t}. Apart from null boundary values, I_t is independent, P_t disjoint from it, and N(I_t)⊆P_t. By integrating the signed level sets,
 T=Σ_i deg_c(i) x_i=∫₀¹[vol_c(P_t)−vol_c(I_t)]dt.
If x_v=1, every P_t contains v, so the integrand is at least D_+(v); if x_v=−1, every I_t contains v, giving D_−(v). Conversely for a minimizing I set x=−1 on I, +1 on N(I)∪{v} (positive case) or on N(I) (negative case), and zero elsewhere. This gives admissible slacks and total exactly D_±, hence sharpness.

The denominators are strictly positive: for nonempty I the surplus is the weight of all non-I edges incident to N(I), with edges inside N(I) counted twice. If zero, I∪N(I) would form an entire connected bipartite component, impossible here. For the positive case empty I contributes deg_c(v)>0. On a bipartite connected graph the same formula correctly gives zero in both orientations by taking one shore, reflecting the genuine alternating null direction. For an unweighted odd cycle the positive lower bound 2 follows from the surplus and even degrees, and I=∅ attains it. For the negative case a maximum alternating independent set containing v leaves one more neighbor than its size and gives the same 2. All statements are homogeneous; if the underlying masses must be nonnegative, small multiples of these optimizing deviations about a positive base mass are still admissible.

## Each sharp constant is one minimum cut

Make separate positive and negative copies P_i,I_i of each vertex. Require closure under I_i→P_j whenever ij is an edge. Give selected positive copies cost +deg_c(i) and selected negative copies cost −deg_c(i), and force the two copies of v to opposite sides in the chosen orientation. This is the ordinary minimum weight closure problem, realized by a source–sink cut with finite positive costs and implication arcs larger than the total finite costs.

The closure relaxation allows overlap of the selected sets I,P, but that does not improve the optimum. Remove I∩P from both. The cost is unchanged. A vertex remaining in I cannot be adjacent to a removed vertex: the removed vertex belonged to I before deletion, which would have forced the remaining vertex into P. Thus the surviving sets still satisfy N(I)⊆P and are disjoint, making I independent. Anchor constraints are untouched. The optimum is exactly the displayed D_±, so computing the sharp stability coefficient does not require enumerating independent sets.
