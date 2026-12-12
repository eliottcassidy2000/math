# Exact finite run-profile counts and their endpoint lattice

The tilted Gaussian law identifies the missing traffic directions. This note recovers the **integer** support and gives an exact coefficient for every joint traffic and run-length profile, before taking a saddle. It combines the Hamiltonian run encoding with the last-exit tree of an Euler trail.

Let D be the quotient. Fix the class sizes k_i, start class a and final class b. Let m_ij be the desired number of transitions i→j between maximal class runs, and d_i the row sum of m. Require column balance
```
sum_j m_ij − sum_j m_ji = 1_(i=a)−1_(i=b).
```
The number of visits (runs) in class i is r_i=d_i+1_(i=b). Assume all classes are visited and that the positive transition support has an in-arborescence toward b. The one-class zero-transition edge case is simply the unique path in the transitive class.

## Exact traffic and length read

Let τ_b(m) be the weighted in-arborescence sum of the transition multigraph, with m_ij parallel arcs. The number of possible run-class words is
```
W_ab(m) = τ_b(m) · product_i (d_i−1+1_(i=b))! / product_(i,j) m_ij!.
```
For the proof, temporarily distinguish the parallel transition arcs. In any successful walk, the last exit of every i≠b forms a tree directed to b. Conversely choose this tree, order each outgoing list with that edge last, and walk from a by using the next unused outgoing arc. Balance permits the walk to stop only at b. If arcs remained unused there would be a vertex with unused outgoing edges, whose unused last exit follows the tree; propagating through the residual balanced degrees would force an unused outgoing edge at b, a contradiction. This gives the factorial and tree factors. Forgetting the distinct names divides by exactly the parallel factorials.

If n_(i,l) is the desired count of length-l runs in class i, and all lengths are specified, multiply W_ab(m) by
```
product_i [ k_i! · r_i! / product_l (n_(i,l)! · (l!)^(n_(i,l))) ].
```
Indeed assign the lengths to the ordered run slots, then partition the labelled sites into those slots. Every slot has a unique internal order because its class is transitive. Require Σ_l n_(i,l)=r_i and Σ_l l n_(i,l)=k_i.

If only lengths 1,…,L are read, set R_i=r_i−Σ_(l≤L)n_(i,l) and K_i=k_i−Σ_(l≤L)l n_(i,l). The ith multiplier instead is
```
k_i! r_i! / [ R_i! · product_(l≤L)(n_(i,l)! · (l!)^(n_(i,l))) ]
    × [z^(K_i)] (sum_(l>L) z^l/l!)^(R_i).
```
Thus the unobserved lengths contribute a one-dimensional positive coefficient, not a hidden multivariate feasibility test. It is nonzero precisely when R_i=K_i=0, or when R_i>0 and K_i≥(L+1)R_i (with all recorded quantities nonnegative).

## No hidden integer congruence near the positive saddle

Choose |E|−r+1 coordinates by omitting the r−1 edges of any spanning tree of the quotient's underlying graph. The endpoint balance then reconstructs the omitted traffic entries by integral leaf recursion. Thus all free traffic entries, together with the rL marked run-count entries, have the full integer lattice as coordinates. In a sufficiently small linear-sized neighborhood of the positive tilted profile, all reconstructed edge counts stay positive and the above tail inequalities are strict, since positive conditioned Poisson has positive mass on every length. Therefore every nearby integer point in those coordinates occurs. A periodic quotient's run-count residue is already implicit in the edge-flow balance with its specified endpoints; it adds no further hidden lattice index.

This identifies which data are truly redundant, complements the Gaussian rank, and gives a finite count suitable for endpoint-resolved local saddle analysis. The remaining local asymptotic is not asserted here.
