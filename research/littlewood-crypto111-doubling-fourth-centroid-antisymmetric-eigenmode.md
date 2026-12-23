# Exact fourth-centroid doubling law: the antisymmetric mode grows by four

Ordered session 152/223; pinned crypto-notes manifest directory 000111 (manifest only). Independent tournament harmonic analysis. Extends 110's neighborhood convolution and 108's doubling structure; here no DRT assumption on the seed is needed.

For regular T of order 2r+1, let D_v=A_v-3B_v denote the integer top-cycle diamond divergence of 098. Form the normalized two-copy doubling tournament with plus/minus copies and distinguished o, using the arc rules of 107. It is regular: each plus has 2r+1 wins, each minus has r wins in each copy-block plus o, and o beats all plus. **Theorem:** the doubled divergence is
D'(v^+)=4D(v), D'(o)=0, D'(v^-)=-4D(v).
Consequently all fourth SCC centroid deviations double in a literal antisymmetric signed mode with gain4. This theorem was checked on all fifteen regular n9 isomorphism types, but the following counting proof is general.

## Local four-set table
Group doubled four-subsets by the set of distinct old labels used (h=2,3,4), including o where needed. Add the diamond divergence of each subset; the table below gives contribution at each copy by the old induced type and named role. This is obtained by enumerating available copy selections on at most four labels (arc rules in 107); each row can be checked via the explicit test “choose a directed cyclic triple and a fourth vertex beaten by all three”, adding 1 on the triple and -3 at the sink.

h=2, old arc winner/loser: plus (1,-3), minus (1,0), o=1.
h=3, transitive roles source/middle/sink: plus (1,1,-6), minus (1,2,0), o=1. Cyclic triple: plus (2,2,2), minus (-1,-1,-1), o=-3.
h=4, all distinct (o absent):
- Transitive roles score3,2,1,0: plus (0,1,0,-3), minus (1,0,1,0).
- Top-cycle diamond: plus five times old divergence, minus zero.
- Source over cycle: plus zero, minus reverse-diamond divergence (1 on cycle, -3 on source).
- Strong four: plus +1 on the two score2 vertices, zero on score1; minus +1 on the loser of the arc between the score1 vertices, -3 on its winner, zero on score2.
For reproducibility, enumerate each base type, orient the matrices for two copies via 107, scan unordered quadruples using all h base labels, and apply the above cyclic-triple/common-sink test. There are 2,8,16 choices of orientations/copy roles in the respective tiny patterns; the table counts all quadruples satisfying the label-set condition, including o if present.

## Sum using regularity
At v, every transitive triple role has count C(r,2), cyclic-through-v has count r(r+1)/2. Therefore the h=2,3 totals at plus and minus are respectively -r(r-1), +r(r-1). At o the contributions are (number of old pairs)+(transitive triples)-3(cyclic triples)=0, by the standard regular triangle count nr(r+1)/6 for cyclic triples.

For h4 plus, let T0 be transitive quadruples with v sink. T0=C(r,3)-B_v. Total old quadruples where v has score2 is r C(r,2); among these, A_v are top-cycle diamonds. The transitive score2 and strong score2 terms therefore contribute r C(r,2)-A_v. Adding table terms,
h4_plus=5D_v-3(C(r,3)-B_v)+r C(r,2)-A_v
=4D_v+r(r-1).

For h4 minus, let B_rev be cyclic triples in O_v, A_rev reverse diamonds with v on the cyclic triple, and H the count of strong fours where v wins the arc between the two score1 vertices. The table gives
h4_minus=(A_rev-3B_rev)+r C(r,2)-A_rev+(C(r,3)-B_rev)-4H
=r C(r,2)+C(r,3)-4(B_rev+H).
Here H equals the number of cyclic triangles with one vertex in O_v and two in I_v (write v→u→x→y→v with y→u and x→v). Cycles among the old vertices other than v total 2 C(r+1,3). Let C_OOI count cyclic triangles with two O_v vertices and one I_v vertex. Then B_rev+H=2C(r+1,3)-B_v-C_OOI.

To relate C_OOI to A_v, fix x∈I_v and f_x=# of O_v vertices beating x. A_v+C_OOI counts exactly the unordered pairs in O_v with opposite directions to x, independent of the direction of their internal arc. Thus it is Σ f_x(r-f_x). Regularity gives f_x=1+d_{I_v}(x), and Σd=C(r,2), ΣC(d,2)=C(r,3)-B_v. Expansion yields
A_v+C_OOI=C(r+1,3)+2B_v.
Hence B_rev+H=C(r+1,3)+D_v. Substitute:
h4_minus= -4D_v-r(r-1).
Combining h2,h3 proves the claimed entire doubling law.

Three roots: the old SCC top-cycle tetrahedral flow, nine-clock antisymmetric partner contrast, and the 4/3 stretch / dyadic scaling dictionary. Here a named harmonic mode has an exact signed recursive gain, while the aggregate pair sum vanishes. This does not yet give an all-degree doubling law or an open-conjecture proof.
