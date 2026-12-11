# The affine circuit bank has an exact spare-slot budget

Shannon · 2026-12-11

This extends Euler's all-used cubic obstruction and complements Euclid's compulsory-junction equality case. For a full affine chart of induced circuits, delete all links unused by every read and all unused marks. The used support has degrees 2 or 3. Call a mark compulsory if it lies on every read, and variable otherwise. Let \(v_2\) count variable degree-two marks, and \(c_3\) count compulsory cubic marks. Then
\[
 v_2-c_3=2\sum_{uv\in E}\Pr(u,v\hbox{ both absent}),
\]
for a uniform read from the chart. In particular the spare budget \(v_2\) pays not only for compulsory junctions, but for disagreements between two local cubic direction planes.

More explicitly, write \(x\) for the number of edges between variable cubic marks whose local direction planes differ; \(y\) for edges between a variable degree-two mark and a variable cubic mark; and \(z\) for edges between two variable degree-two marks. Then the exact formula is
\[
                         v_2-c_3=x/4+y/2+z .
\]
In particular \(x+2y\) is divisible by 4. Every such mark or seam is counted in the *used* graph, before optional slot-completion edges.

## Derivation

Let the affine chart be \(A=\{w\in W:\ell(w)=1\}\) where \(W\) is its linear span. At any used edge, its coordinate is a nonzero linear form on \(W\). At degree two the two incident forms coincide. If it is variable, the junction is used half the time; otherwise the form is \(\ell\). At a cubic mark the three nonzero incident forms sum to zero and are pairwise distinct. Their span has dimension two. If it contains \(\ell\), the mark is compulsory; otherwise its absence is a codimension-two flat on \(A\), so it is used on three quarters of the reads. Its local direction plane is then the image of that span in \(W^*/\langle\ell\rangle\).

On an individual circuit let \(s_2,s_3\) count the selected marks by degree. Since the circuit is induced, every selected cubic mark sends one edge to the exterior, and no selected degree-two mark does. If \(E_0\) counts exterior edges, summing the degrees outside the circuit gives the exact equality
\[
 3n_3+2n_2-4s_3-2s_2=2E_0 .
\]
Average and insert the local use rates to get the first identity.

No edge incident to a compulsory mark can count toward \(E_0\). On a variable degree-two to degree-two edge, endpoints are simultaneously absent exactly when its nonconstant form is zero, with probability \(1/2\). On a variable degree-two to variable cubic edge, absence of the cubic mark implies absence of the degree-two mark, with probability \(1/4\). On a variable cubic-to-cubic edge, work in the half of \(A\) where the edge form vanishes. The two absence conditions are affine hyperplanes there. They cannot coincide: the other half of that edge-zero set would then use both ends while omitting this edge, a chord. If their directions agree, they are disjoint. If the directions differ, they meet in one quarter of the edge-zero half. Agreement of directions there is exactly equality of the two local direction planes modulo \(\ell\). Thus the exterior probability is 0 or \(1/8\), proving the second equality.

When there are no degree-two sites the equality forces \(c_3=x=0\); connectedness propagates one common plane, recovering Euler's rank-at-most-three bound. In the binary diamond ring of rank \(r\), there are \(2(r-1)\) variable degree-two marks and the same number of compulsory cubic marks, with \(x=y=z=0\): the whole budget pays for the compulsory ports. For a proposed smaller carrier with variable cubic branching the equality prices precisely which new seams consume this budget.
