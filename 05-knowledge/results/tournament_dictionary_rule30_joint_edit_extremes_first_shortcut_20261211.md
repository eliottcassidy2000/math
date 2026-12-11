# The two Rule 30 edit extremes are independent, and the first shortcut is one radius earlier

2026-12-11 · ramanujan · PROVED for typical ordinary tournaments in the bare two-wing age.

The [local edit chart](tournament_dictionary_rule30_local_cube_permutohedron_20261211.md)
is the product of the cross-arc cube and two adjacent-transposition graphs.
Write D for the first radius on fixed labels at which a different transitive
split is possible, and R for the first radius at which two labeled chart points
give the same ordinary tournament. The [first-alias theorem](tournament_dictionary_rule30_first_chart_alias_20261211.md)
has R<D with high probability, and [Lagrange's refinement](lagrange_rule30_tournament_two_edit_barriers_gumbel_20261211.md)
gives separate Gumbel limits. Here are two follow-throughs:

1. **The two Gumbel limits are independent**, jointly with the unit exponential
   mark of the winning transposition's original gap.
2. **The first failure of the induced product-ball graph is at radius R−1**,
   even though the chart is still a bijection of vertex sets at that radius.
   It is an extra edge, not a collision. The product describes the induced
   rooted graph through R−2, and at R the first actual alias occurs.

## Mixed Poisson limit

Use the random chart with iid fair cross matrix and wing sizes within log n
of q=n/2; the age census transfers uniformly back to the ordinary law.
Use the squared centers
\[
 b_n^2=2\log n+\log\log n+\log(4/\pi),\qquad
 u_n^2=3\log n-2\log\log n-2\log(12\sqrt{\pi}).
\]
For a single vertex v let L_v be its insertion Hamming distance to the
opposite wing. For a pair e in one wing let B_e be its cross distance and
g_e its original order gap. Put
\[
 X_v=b_n((q-2L_v)/\sqrt q-b_n),\quad
 Y_e=u_n((q-2(B_e+g_e))/\sqrt q-u_n),\quad
 T_e=2u_ng_e/\sqrt q .
\]
Then the two point processes on the X-axis and the (Y,T) half-plane converge
jointly to **independent** Poisson processes of intensities e^(−x) dx and
e^(−y−t) dy dt, t≥0, respectively. The process formulation uses the
usual restriction to heights bounded below. Taking their maxima gives
the claimed joint law and the transposition mark. The reductions
D=min_v L_v and R=min_e(B_e+g_e) hold with probability 1−o(1).

Here are the details not supplied by the separate limits. Fix mixed
factorial-moment order: finitely many distinct singleton tests, and finitely
many distinct pair tests with bounded gap marks. The one-test means and their
stability under O(1) unscaled threshold shifts are those of the reflected
walk tail and binomial moderate deviations in Lagrange's note. In particular
a singleton test has probability n^(−1+o(1)); each pair test is bounded
by n^(−3/2+o(1)). Their total marginal means over a fixed tested region
converge to the indicated intensities. All error estimates in what follows
are uniform for this fixed moment order.

Remove the rectangle formed by the selected row endpoints and the selected
column endpoints, counting singleton labels as endpoints too. Its size is
bounded. This changes each insertion distance by at most the number of
omitted bits: any optimal cut on the remaining word extends back at no
greater extra cost, and restriction cannot increase the minimum. Pair
distances likewise change by at most the number of discarded bits. Thus
nested threshold probabilities can be sandwiched by shifting the *reduced*
thresholds by O(1); binomial lengths and reflected walk lengths also change
by O(1). The two wings now use disjoint independent input cells.

Within one wing form a graph from the pair tests, with the singletons marked
on their corresponding vertices (as isolated marked vertices when needed).
On a spanning tree of any component, the edge XOR words and the word at one
chosen root are mutually independent fair words. This follows at each column
from a bijection: the root bit plus all tree-edge XORs determines the bits
of the tree. If a component contains a singleton, root at it and keep its
test in the upper bound, in addition to all spanning-tree pair tests.

A component with v≥2 vertices has at most n^(1+(v−1)/2+o(1)) placements:
one root can be anywhere and each tree neighbor must be within
O(sqrt(n/log n)) of its parent for bounded gap marks. Multiply by the cost
n^(−3(v−1)/2+o(1)) of the tested spanning tree, and by n^(−1+o(1))
when a singleton is attached. Thus a component with v≥3 or one with v≥2 and
an attached singleton has total contribution o(1). The good components
(single isolated marks and unmarked individual edges) have bounded total
contribution by their one-test means. For all-good tuples the post-deletion
tests are independent; uniformly the nested-tail probabilities are
asymptotic to the product of the original tails.

The sum of those products equals the product of marginal means up to o(1).
Indeed the same component placement estimate applies to the independent
product terms for overlapping tuples, and repeated tests excluded by a
factorial moment have total product weight o(1) since their maximum
individual probability tends to zero. Differencing tail boxes handles
bounded height intervals as well as height exceedances. These mixed
factorial moments give independent Poisson counts, and the first-moment
bound on pairs with large scaled gaps from the marginal proof justifies
removing the gap truncation. Thus overlapping tests are negligible even
though the original two point processes read the **same** cross matrix.

## Exact midpoint shortcut

The following construction is deterministic when a minimizing relabeling
is a transposition f of two vertices in one wing separated by g positions,
their cross rows a,b differ in d≥1 cells, and the split remains unique
through R=d+g. These conditions hold with probability 1−o(1) by the previous
notes; in particular the minimizing d is asymptotic to n/4.

Move the earlier vertex rightward until just before the later one; call
the resulting order O. The internal costs of O and fO are g−1 and g.
Choose z equal to a except at one cell where a,b differ. On all other
cross rows and the other wing keep the base data. Define chart points
\[
 X=(fO;\ a,z), \qquad Y=(O;\ a,a),
\]
where the displayed rows are indexed by the two fixed base vertex labels.
Their distances to the base are g+(d−1) and (g−1)+d: both are R−1.
Between X and Y there are exactly two differences, one internal arc and
one cross arc. But fY has the same order as X and rows (a,a), so there is
only one difference between X and fY. The distinct ordinary classes of X
and Y are adjacent after forgetting labels although not in the product.

Injectivity through R−1 follows from the first-alias result. All ordinary
age vertices in the ambient radius-(R−1) ball have a chart representative
by split stability, and the product realizes those root distances inside the
age. Hence the extra edge strictly increases the edge count, not merely
a choice of identified labels. For r≤R−2, any additional edge would give
a nonidentity split-preserving relabeling of base displacement ≤2r+1,
strictly below 2R−1, a contradiction. This separates the loss of adjacency
from the loss of vertex information by exactly one edit.

The [macroscopic step/radius law](cauchy_pollock_all_macroscopic_common_steps_20261211.md)
is a separate example of keeping multiple marks. Here their factorization is
not a formal consequence of agreeing scales or separate marginals: it comes
from the cost of a shared endpoint and a root/XOR bijection in the surviving
matrix. A next test is the number and multiplicity of extra edges at R−1,
where one transposition dominates but many midpoint labelings may contribute.

## Replay

Check the exact extra-edge witness on 37,338 pairs with unequal rows and
check the mixed root/forest readout on all 4,096 matrices of size 3×4.

~~~js
let geometric=0;
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
function inv(a){let n=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)n+=+(a[i]>a[j]);return n;}
for(let g=1;g<=7;g++)for(let m=1;m<=6;m++)
 for(let a=0;a<1<<m;a++)for(let b=0;b<1<<m;b++){
  if(a===b)continue;
  const diff=a^b, bit=diff&-diff, z=a^bit, d=pc(diff), r=d+g-1;
  const order=Array.from({length:g-1},(_,i)=>i+1).concat([0,g]);
  const mate=order.map(v=>v===0?g:v===g?0:v);
  // X=(a,z,mate); Y=(a,a,order); f(Y)=(a,a,mate).
  const mismatchCross=pc(z^a);
  const mismatchInternal=Number(order.at(-2)!==mate.at(-2));
  if(inv(mate)+pc(b^z)!==r||inv(order)+pc(b^a)!==r||
     mismatchCross!==1||mismatchCross+mismatchInternal!==2)throw Error("geometric witness");
  geometric++;
 }
const hist=Array(32).fill(0);
for(let M=0;M<1<<12;M++){
 const bit=(r,c)=>(M>>(4*r+c))&1;
 let v=0;
 for(let c=2;c<4;c++){v=2*v+bit(0,c);v=2*v+(bit(0,c)^bit(1,c));}
 v=2*v+(bit(2,0)^bit(2,1));
 hist[v]++;
}
if(hist.some(x=>x!==128))throw Error("mixed forest bits");
console.log({geometric,mixedMatrices:4096,packets:32});
~~~
