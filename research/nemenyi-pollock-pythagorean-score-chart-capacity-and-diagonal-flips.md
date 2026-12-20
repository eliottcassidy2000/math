# Sharp score-chart capacities for a Pythagorean Pollock exchange

Let \(X\ge B>0\) and \(X^2+B^2=C^2\) be integral, let \(t\ge0\), and put \(L=X+B+t\). Use the centered four-slot offset
\[
 d(x,y,z)=(x+y+z,\ x-y-z,\ -x+y-z,\ -x-y+z).
\]
The equal-radius exchange \(d(X,B,t)\to d(C,0,t)\) keeps the sums of the offsets and of their squares. This is the four-slot Pythagorean cubic exchange. We ask for the exact cost of implementing it by orientation flips on two named score charts, not for an integer Pollock representation theorem.

For each available edge put \(n\) individually distinguishable orientable copies on it. A vertex score is its outdegree minus \(n\deg(v)/2\). The continuous charts are the graphical zonotopes of the cycle with edges 13, 14, 23, 24 and of \(K_4\), respectively. The former is affinely a rhombic dodecahedron, since its four cyclic generators sum to zero and any three are independent, as for four regular tetrahedral directions. The latter is the truncated-octahedron permutohedron by [Postnikov, Proposition 2.3](https://math.mit.edu/~apost/papers/permutohedron_full.pdf#page=5). The affine identification of the cycle does not assert a Euclidean isometry; the equal-radius calculation is in the original common scores. See also the [archived score solids](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c).

## Exact results

* The minimum cycle capacity is \(n=\max(L,2t)\).
* The minimum complete-chart capacity is the least even integer \(n\ge\max(C,t,2L/3)\).
* At either minimum capacity the shortest realization takes exactly \(2B\) flips.
* At any feasible even complete-chart capacity, among shortest realizations the minimum number of flips on **each** restored edge, 12 and 34, is the same:
\[
 u_{\min}=\max(0,X+B+C-2n).
\]
In particular, if the restored edges may carry orientations but cannot be flipped, the shortest realization additionally requires \(2n\ge X+B+C\).

## Cycle proof

Write \(w_{ij}/2\) for the signed coefficient on \(e_i-e_j\); thus \(w\in[-n,n]\) and \(w\equiv n\pmod2\). Vertex 1 requires \(n\ge L\); the sum on \(\{1,4\}\) requires \(n\ge2t\) because only two edge bundles cross that cut. In edge order (13,14,23,24), if \(n=L\ge2t\), use
\[
 (L,L,2(X-B+t)-L,L-4t)
 \quad\longrightarrow\quad
 (L,2(C+t)-L,2(C+t)-L,L-4t).
\]
If \(n=2t>L\), use
\[
 (2t,2(X+B),2(X-B),-2t)
 \quad\longrightarrow\quad
 (2t,2C,2C,-2t).
\]
The listed coefficients are admissible and have the prescribed scores. The two changed bundles lose \(p=X+B-C\) and gain \(q=B+C-X\) copies, with \(p,q>0\) and \(p+q=2B\). Each flip changes two scores by one; the endpoints differ by \(4B\) in their \(\ell^1\) norm. This gives the matching lower bound.

## Complete-chart proof

Integral centered scores require even \(n\) on a degree-three graph. The exact feasibility inequalities are \(|d_i|\le3n/2\) and \(|d_i+d_j|\le2n\); they are the cut conditions for integral bounded edge flow. The largest absolute singleton score across the two endpoints is \(L\); the largest absolute pair sum is \(2\max(C,t)\).

Every shortest orientation exchange moves score only from losing vertices 1 and 3 to gaining vertices 2 and 4. Its amounts, in the ordered directions \(1\to2,1\to4,3\to2,3\to4\), must be
\[
 (u,p-u,q-u,u),\qquad 0\le u\le p .
\]
For simultaneous feasibility, tighten each initial edge coefficient interval \([-n/2,n/2]\) so both its original coefficient and its prescribed changed coefficient stay in the box. On cuts with movement across the cut in one direction, the tightened condition is just the ordinary cut condition for both endpoints. The only mixed cuts, up to complements, are \(\{1,2\}\) and \(\{1,4\}\). Their nonautomatic inequalities reduce to \(u\ge 2X+q-2n\) and \(u\le2n-2t\), respectively. For instance the first cut has initial sum \(2X\) and tightened upper endpoint \(2n-(q-u)\); its lower bound is automatic because \(p\le n\) and \(X\ge0\).

Take \(u=u_{\min}\). It satisfies \(u\le p\) since \(n\ge C\), and \(u\le2n-2t\) since \(n\ge t\) and \(X+B+C+2t\le2L\le4n\). The integral cut criterion then supplies coefficients for the first orientation satisfying every tightened box. In each changed edge bundle choose nested sets of oriented copies so that exactly the requested copies flip. The mixed cut \(\{1,2\}\) rules out any smaller answer for either restored edge.

## Literal witness and figurate totals

Take \((X,B,C,t)=(16,12,20,4)\). The scores are \((32,0,-8,-24)\to(24,16,-24,-16)\). The cycle needs 32 copies per edge and the complete graph 22; both use 24 flips. At complete capacity 22 every shortest exchange uses at least four copies on **both** restored edges. In complete edge order (12,13,14,23,24,34), here are centered coefficients (not doubled):
\[
 (10,11,11,-1,11,2)\quad\longrightarrow\quad (6,11,7,11,11,-2).
\]
If the restored edges cannot flip, even with all six edges available this example needs capacity 24 for the shortest exchange.

Indeed \(\sum_i d_i^2=4(x^2+y^2+z^2)\) and \(\sum_i d_i^3=24xyz\). At a common integer center \(m\ge L+1\), use the four positive indices \(m+d_i\) and the tetrahedral and octahedral polynomials \(j(j+1)(j+2)/6\) and \(j(2j^2+1)/3\). The move from the first tuple to the second decreases their four-term totals by \(4XBt=3,072\) and \(16XBt=12,288\) in this example. Adding any unchanged terms preserves the difference. Neither this orientation certificate nor equality of quadratic moments proves that those differences span the five- or seven-term representation targets.
