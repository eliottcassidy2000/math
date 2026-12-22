# Erdős 151: the mixed square–pentagon ledger has a linear excess

December 22, 2026. Conditional on the established fully pinched cubic degree-nine minimum-counterexample reduction, this strengthens the [three-incidence cluster bound](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624) using the [opposite-edge return obstruction](https://github.com/eliottcassidy2000/math/commit/ffe78e21845fc829462acf5603cb80103adec71e). It does not establish unrestricted Erdős 151.

Let N,S,T be module, square, pentagon counts. Let U be the square-covered vertices, K the square-connected clusters, c their number, I the total pentagon incidences in U, Y the repeated pentagon memberships outside U. Every nonsquare vertex is on a pentagon. Set

    A = 2S+2c-|U|, B = I-3c, D = A+B+Y.

Both A and B are nonnegative, by the earlier theorems. The corrected exact ledger is N=2S+5T-c-D.

**Theorem.** c <= 5D. In particular
    N <= 2S+5T-c-ceil(c/5).

### 1. Four ports are all a square cluster gets
Consider the union of its square edges. Its vertices have degree 2 or 3. Start with a single square and add the other squares in overlap-connected order. Each step shares an edge and adds at most two vertices. If it adds two vertices, it adds three edges; if it adds one vertex, it adds at least two edges; if none, it adds at least zero. Thus 3v-2e, which counts the degree-two vertices of the union, never increases from its initial value four. Only these vertices can accept an edge from outside the square union. This is an exact physical-port count, independent of the cluster's length or square multiplicity.

Call a cluster good if its contributions to both A and B vanish, bad otherwise; write g,b for their counts, so b<=A+B and g+b=c. A good cluster is a ladder, since attaining the vertex bound means every added square shares an edge and adds two vertices, and in cubic degree the only possible attachment is an end rung. It has exactly three pentagon incidences. A pentagon meeting any square vertex must share an edge with a square in cubic degree. Thus the good cluster meets exactly one pentagon, in a contiguous three-vertex run (two disjoint runs would use at least four vertices). The two boundary vertices of the run are necessarily two of the four external ports. The two internal pentagon edges are square-union edges: an extra non-square edge at either boundary would use the sole external port already occupied by the exterior pentagon edge.

The two ports at the ends of a length-two internal path are either opposite vertices of one square, or the end vertices along one rail of a two-square ladder. A longer ladder has no such pair. Hence a good cluster is a single or double square; all unused ports lie on exactly one square. At most one port can accept an off-pentagon edge from a square-free source on a unique pentagon: the middle vertex of the three-vertex run in the single-square case. For the double square that middle vertex has degree three inside the union. The other off-pentagon ports lie on exactly one square and no pentagon, and are excluded by Hardy's seam rule.

### 2. The demands and the payment cancellation
The pentagons P associated to good clusters are all distinct (each uses three vertices of its own disjoint cluster). Each has exactly two remaining positions. Let L be the total number of these positions lying in bad square clusters. If there is such a contact, both remaining positions belong to that bad cluster and share an edge: any intersection with a square cluster contains an edge, and there are only two positions left. Both are external ports of that bad cluster, each already spending its outside edge on P.

Delete also remaining nonsquare positions of repeated pentagon membership. Their total multiplicity over all pentagons is at most 2Y, since a vertex appearing r>=2 times contributes r<=2(r-1). We obtain at least 2g-L-2Y distinct square-free vertices V on unique pentagons P, with a third connector off P.

Hardy's opposite-edge lemma pins the extra center of that connector to the opposite edge of P. For either nonsquare position of a good pentagon, the opposite edge is entirely within its three-vertex good-cluster run. Both endpoints have unique pentagon membership by goodness. Consequently the connector cannot reach a square-free vertex U on a unique pentagon: the same named center would have to be opposite in U's pentagon, which must then be P, and UV cannot be a chord of P in a triangle-free graph. It also cannot reach a vertex on a unique square and no pentagon, by Hardy's local seam obstruction. None of these demanded connectors can itself lie in ANY pentagon, because its source belongs to a unique pentagon and the edge is off that pentagon.

The only possible target budget is:
- at most g ports in good square clusters, as above;
- at most 4b-L ports in bad clusters (four per cluster, minus the ports already spent on good pentagons; these cannot receive off-pentagon connectors);
- at most Y off-pentagon edges into nonsquare vertices of repeated pentagon membership. Indeed each such vertex uses at least two edges on pentagons and has at most one off-pentagon edge; there are at most Y such vertices.

Every source needs one edge and these target slots cannot be reused. Therefore

    2g-L-2Y <= g+4b-L+Y,
    g <= 4b+3Y,
    c <= 5b+3Y <= 5(A+B)+3Y <= 5D.

This simultaneously excludes equality of the previous cover ledger and prices the named ports that could rescue an otherwise exhausted ladder. The critical cancellation is L: a bad-cluster contact that saves two outside demands also consumes the same two available ports. No assumption that all pentagons are disjoint or that all clusters overlap another square is used.

### Archive mechanisms
- [Trefoil Berggren return / Moore observer voltages](https://github.com/eliottcassidy2000/math/commit/fca5da7592ce96637934611b78a94faa61ec624f): a folded Gram can miss transport, whereas two marked contacts recover it. The named opposite edge, not the mere count of returns, forces the same physical center.
- [Anisotropic simplex cap allowance](https://github.com/eliottcassidy2000/math/commit/d7c9162a57aa34ac94550988ef593c32c0e6c62a): the sharp bound charges actual removed grid spacings. The four-port proof likewise keeps 3v-2e rather than overcounting a union by its square count.
- [Pell phase-bank crossover](https://github.com/eliottcassidy2000/math/commit/1f756c6eaf38208203c56abb2222ef810cb4c71e): a rank/row-sum obstruction gives a lower bound on the residual missing mode. Here a finite supply/demand obstruction yields a linear residual in the cover deficit.

The next challenge is to make the positive defect carry along every bad square cluster instead of charging it once.
