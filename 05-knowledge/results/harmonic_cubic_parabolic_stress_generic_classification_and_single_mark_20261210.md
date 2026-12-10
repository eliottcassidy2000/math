# Only K4 and K3,3 force a cubic parabolic stress

December 10, 2026. [Hadamard's cubic stress transport](harmonic_petersen_parabolic_jet_stress_gain_and_exact_depth_20261210.md) reduces the last edge pivot to cycle gains. The following classification says exactly when the graph forces that pivot to vanish, and otherwise finds one label that reads its full arithmetic depth.

Let \(G\) be a connected simple cubic graph. At pairwise distinct labels \(a_i\) consider the edge matrix with rows \(Y_j-Y_i+a_i z_j-a_j z_i\). Then over a field with algebraically independent labels there is a nonzero stress **if and only if \(G=K_4\) or \(K_{3,3}\)**. Both exceptional graphs have their one stress at *every* distinct labeling. Every other graph has a simple cycle with an outside vertex incident to exactly one vertex of that cycle. That outside label is a single sufficient mark in the following sense:

* Over a finite field of size \(Q\ge |V|\), among uniformly random injective labelings the chance of a stress is at most \(1/(Q-|V|+1)\).
* Over a DVR with distinct residue labels, start at any exactly balanced chart, if one exists. Move just that outside label by a nonzero increment of valuation \(h>0\). The last edge pivot then has **exactly** order \(h\). At ordinary length-two jet gap \(w\) in odd residue characteristic this gives the capped order \(\min(h,w)\) in the corresponding excess over complete testing.

## A cycle with one exposed outside label

For a cycle of length equal to the girth \(g\), the third neighbor at each cycle vertex lies outside: otherwise there is a shorter chord cycle. If \(g\ge5\), no such outside vertex can serve two cycle positions, since this would create a cycle of length at most \(2+\lfloor g/2\rfloor<g\). Thus every third neighbor is exposed.

For a triangle, if no outside label is exposed, the three outside incidences must all use the same vertex. Cubicity then closes the component as \(K_4\). For girth four two adjacent cycle vertices cannot share an outside neighbor (that creates a triangle). Thus failure to expose one forces the neighbor pattern \(x,y,x,y\) around the four-cycle, with \(x\ne y\). Use the new four-cycle obtained by replacing one vertex by \(x\), which touches its two opposite neighbors. The new outside neighbors include the two copies of the deleted vertex, one occurrence of \(y\), and the third neighbor of \(x\). Unless that third neighbor is \(y\), there is an exposed vertex. If it is \(y\), all six vertices have full degree three and form \(K_{3,3}\). Connectivity rules out other components. This proof always finds a witness cycle of length \(g\) itself.

## The exposed label is an affine gain marker

In the cycle \(v_0,\ldots,v_{\ell-1}\), let \(t_i\) be the third neighbor of \(v_i\). Substituting the primitive local stress directions
\[
 d_{ij}=\left(\prod_{k\in N(i),\,k\ne j}(a_j-a_k)\right)^{-1}
\]
into the gains \(-d_{ij}/d_{ji}\) gives the cycle product
\[
 \prod_i \frac{a_{v_{i-1}}-a_{t_i}}{a_{v_{i+1}}-a_{t_i}}.
\]
The two signs in each ratio cancel. If \(t\) is exposed, fix every other label and write \(x=a_t\); the cycle equation becomes
\[
 A(u-x)=B(v-x),\qquad u\ne v,\quad A,B\ne0,
\]
for fixed products of differences \(A,B\). If \(A=B\), there is no solution. Otherwise there is a single candidate for \(x\). This gives the generic and finite-field assertions without a large-polynomial degree count.

At an exact solution over a DVR with distinct residue labels, \(A,B,u-x,v-x,u-v\) are units. From the equality, \(A-B\) is a unit as well: dividing by \(A(v-x)\) exhibits its unit factor \(u-v\). Moving \(x\) by \(\pi^h\) times a unit therefore changes that cycle discrepancy by exactly valuation \(h\), with no denominator loss. Every other cycle discrepancy is divisible by \(\pi^h\) since all were zero initially and all denominators remain units. The cycle ideal, and hence the last pivot, has exact valuation \(h\).

For completeness the exceptions always balance. On \(K_4\), let \(c_i=1/\prod_{j\ne i}(a_i-a_j)\). The antisymmetric edge weights \(c_i c_j(a_j-a_i)\) have both local moments zero, since \(\sum_i c_i a_i^d=0\) for \(d=0,1,2\). On \(K_{3,3}\) use the corresponding three-point barycentric coefficients separately on the parts; the product of the two coefficients, signed by direction across the cut, has both local moments zero by the degree-zero and degree-one identities. These weights are nonzero on all edges. The cubic transport theorem gives at most one stress, completing the classification.

Thus the Petersen balance is a *marked specialization*, whereas the two smaller cubic graphs force their balance without needing a mark. No assertion about existence of an unknown Moore graph follows.
